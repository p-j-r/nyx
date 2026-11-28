+++
title = "Solving, Inspecting Fields, Convergence Checks, and HDF5 Export"
weight = 5
description = "Execute worker-isolated solves, inspect vector components and un-averaged interface fields, run multi-grid convergence checks, and export HDF5 archives."

[extra]
kicker = "TUTORIAL 05 · SOLVING & FIELD INSPECTION"
tabs = "Study · Results"
commands = "solve_run · result_info · convergence_check · figure · export_results"
+++

Clicking **Compute** in the desktop window or calling `nyx.solve_run()` spawns an isolated worker process (`nyx-worker`), checks projected RAM against past runs in `solve_history.jsonl`, solves the finite-element system, and returns modal eigenvalues, effective indices, residuals, and field data back to the interface.

{{ <interactive_figure src="figures/interactive/mode_field.html" number="FIG 09" title="Interactive Colorfigure: A Solved Mode" meta="Colorfigures · 3D Orbit" caption="Toggle **Mode**, **Mesh**, **Arrows**, and **Send a wave** on the silicon wire waveguide to inspect field confinement, `P2` mesh cards, and propagation along `+y`." height="580" /> }}

## Preserving Material Interface Jumps and Checking Convergence

Two habits separate a trustworthy solve from a deceptive picture:

1. **Inspect un-averaged fields:** Normal electric components ($E\_z$, $E\_x$ across horizontal vs vertical sidewalls) jump across high-index silicon boundaries. Both the **Results** tab and `figure()` preserve per-cell values rather than averaging across shared vertices.
2. **Quantify mesh error:** Use **Check convergence** (`convergence_check`) with 2 or 3 nested meshes to compute Grid Convergence Index (GCI) extrapolations, or inspect `layer_frac` alongside $Q = \mathrm{Re}\,f / (2|\mathrm{Im}\,f|)$ on open-boundary PML solves to confirm physical modes are isolated cleanly from absorber modes.

{% <gui_code id="t05-solve" title="Solve, Verify Mesh Convergence & Export HDF5" cli="nyx run solve_and_export.nys --workspace ."> %}
1. In the **Study** tab, click **Compute** to execute the solve inside a worker process (progress and Peak RSS appear in the activity bar; pressing Stop cancels cleanly).
2. Expand **Mesh convergence** below the study options to pick **grids** (`2` or `3 (GCI)`), **finer by**, and **tolerance**, then click **Check convergence**.
3. Switch to the **Results** tab to switch modes/solutions, pick **Field** (`|E|`, `Ex`, `Ey`, `Ez`, or `u`), change **Colours** (`cmap`) or range bounds, and load saved `.h5` runs via **Load stored fields**.
---CODE---
nyx.project_open(path="examples/15_soi_wire.nyx.json")

# Worker-isolated solve + modal readout
nyx.solve_run()
info = nyx.result_info(physics="ems")
for sol in info[0]["solutions"]:
    print(sol["label"], "neff =", sol["eigenvalue"])

# Multi-grid Richardson / GCI convergence verification
conv = nyx.convergence_check(physics="ems", grids=2, factor=0.6, tolerance=1e-3)
print("converged:", conv.get("converged"))

# Save self-contained project + packed HDF5 fields (zero C libhdf5)
nyx.export_results(path="out/soi_wire.h5", wait=True)
{% </gui_code> %}

Exported `.h5` files use pure-Rust `L2ShuffleLzfPacked` chunks containing both field arrays and the embedded project specification, so opening any `.h5` file later in the desktop **Dashboard** restores the geometry, mesh, and plots directly.
