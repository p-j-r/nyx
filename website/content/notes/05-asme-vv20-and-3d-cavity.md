+++
title = "3D Curved Cavities, Un-Averaged Slicing & Epistemic Error Budgets"
date = 2026-11-26
description = "Why vertex-averaged 3D plots hide material interface peaks, how ASME V&V 20 keeps numerical brackets separate from Gaussian error bars, and what 3D cavity solvers trade off in speed and memory."

[extra]
note_number = "05"
crates = "nyx-ems::cavity · femcore::vvuq · nyx-analysis::view3d"
reading_time = "8 min"
+++

Moving electromagnetic simulations from 2D waveguides into 3D cavities adds two numerical hurdles at once. First, the huge gradient nullspace $\nabla H^1(\Omega)$ floods zero frequency with spurious vectors unless projected out cleanly. Second, flat tetrahedra facet curved spherical or metal walls unless the elements themselves curve smoothly.

In `nyx-ems::cavity`, tetrahedral curl-curl assembly uses first-kind tangentially continuous Nédélec elements (`6` Whitney edges per tet at `order = 1`, or `20` DOFs—`12` edge/gradient plus `8` face functions—with quadratic `CurvedTet` integration at `order = 2`), projecting out the discrete gradient kernel inside `projected_shift_invert_complex`.

## Plotting Fields Without Smearing Material Jumps

Consider `examples/20_cavity_3d_spherical_pml.nyx.json`: a `25 mm` air sphere enclosed by a `10 mm` 5-layer spherical PML shell searched near `6.0 GHz`. Solving `3,622` Nédélec DOFs takes **`0.68 s`** and isolates the triply-degenerate fundamental leaky mode (`1.642 + 1.701i GHz`, $Q = 0.483$) plus mode 4 (`2.824 + 2.557i GHz`, $Q = 0.552$).

{{ <plate src="figures/cavity_3d_cutaway.png" number="PLATE 04" alt="3D orthographic cutaway rendering of four modes in an open spherical PML cavity" caption="Orthographic cutaway3d view of 20_cavity_3d_spherical_pml (3,622 DOFs, 0.68 s): triply-degenerate fundamental leaky resonances (modes 1–3) followed by mode 4." meta="20_cavity_3d_spherical_pml · cutaway3d · 3,622 DOFs" /> }}

{{ <plate src="figures/cavity_3d_slice.png" number="PLATE 05" alt="Planar z-slice rendering of un-averaged CellFields inside the 3D spherical PML cavity" caption="Planar slice3d cross-section across z = 0 evaluated directly on per-cell CellFields so normal-field discontinuities across material interfaces stay sharp." meta="20_cavity_3d_spherical_pml · slice3d plane=\"z\"" /> }}

Notice why `view3d` never averages nodal values across shared vertices when drawing `cutaway3d` or `slice3d`: across any permittivity step $\varepsilon$, the normal electric field $E\_\perp$ jumps physically. Averaging across vertices erases that true interface peak. Storing per-cell `CellFields` (`cell_fields[c * nloc + a]`) and evaluating expressions like `|E|` or `abs2(E)` inside each cell preserves every material jump intact.{% <sidenote id="sn-mms" label="1"> %}To test assembly without branching the production code, `femcore::vvuq` defines a zero-sized `SourceField` trait (`UniformSource` in solves; `FnSource` in Method of Manufactured Solutions checks) so tests execute identical quadrature and Piola mappings.{% </sidenote> %}

{% <solver_log cmd="nyx run render_site_figures.nys  # 20_cavity_3d_spherical_pml"> %}
ems: cavity, order=1, dim=3, dofs=3622, seconds=0.6795
  solver_kind: projected_shift_invert_complex, converged: true, restarts: 135
  max_algebraic_residual: 1.0544204088520082e-08
  mode 1: 1.642024e9 + 1.701e9i Hz  (Q = 4.827e-1, layer_frac = 0.9067, res = 5.610e-09)
  mode 2: 1.642024e9 + 1.701e9i Hz  (Q = 4.827e-1, layer_frac = 0.9067, res = 1.054e-08)
  mode 3: 1.642024e9 + 1.701e9i Hz  (Q = 4.827e-1, layer_frac = 0.9067, res = 8.801e-09)
  mode 4: 2.824384e9 + 2.557e9i Hz  (Q = 5.522e-1, layer_frac = 0.7033, res = 2.225e-11)
{% </solver_log> %}

## Keeping Epistemic Bounds Out of Gaussian Error Bars

Across `crates/nyx-engine/tests/validation_*.rs`, benchmarks enforce the ASME V&V 20 explicit `AND` rule. Comparing simulation $S$ against reference $D$, the error $E = S - D$ must satisfy both the fixed tolerance and the combined validation uncertainty:

$$
|E| \le \mathrm{tol}\_{\mathrm{rel}}|D| + \mathrm{tol}\_{\mathrm{abs}} \qquad \text{AND} \qquad |E| \le k \sqrt{u\_{\mathrm{num}}^2 + u\_{\mathrm{input}}^2 + u\_D^2}
$$

When mesh error comes from Richardson refinement, $u\_{\text{num}}$ enters inside the square root. When Prager–Synge gives a deterministic interval $[S\_{\mathrm{low}}, S\_{\mathrm{up}}]$, we never fold its epistemic half-width $\delta\_{\mathrm{ep}} = \frac{1}{2}(S\_{\mathrm{up}} - S\_{\mathrm{low}})$ into Gaussian variance—`verify_epistemic_vv20` adds $\delta\_{\mathrm{ep}}$ linearly outside the radical so numerical bounds stay transparent.

Verified baselines include the `40 × 20 × 30 mm` lossy copper cavity (`TE101` at `6.245676 GHz`, Pozar surface-loss $Q\_0 = 10,806.04$), `NAFEMS T1–T4` thermal checks, and Timoshenko Si/Al bimorph bending.

## Parallel Thread Drift & Absorber Mode Filtering

Two practical trade-offs from large 3D runs matter in production:

1. **Multi-threaded direct factorisation drift (`9480093a` vs. current CI):** 3D electrostatic `AMG` (`dfs`) is bitwise reproducible (`0.000e+00`) from `1` to `8` threads. On `9480093a`, parallel `faer` sparse `LU`/`LDL^T` in 3D `ems` drifted by `3.59e-10` to `1.15e-7` between `1` and `8` threads. Fixed-chunk reduction trees and serial supernodal merges in `FR-29` (`ADR 0125`) cut `ems` drift below `1e-13` in CI (`bug5_ems_thread_determinism_drift`), with the full 418-run fleet re-sweep queued for `v0.3` on the [Convergence & Audit Benchmark report](@/benchmarks/03-convergence-determinism-and-candid-audit.md).
2. **Over-asking near spherical PML shells:** Lossy PML continua often cluster near the search shift. Asking Krylov for a few extra eigenmodes and filtering high `layer_frac` keeps physical cavity modes from being hidden.
