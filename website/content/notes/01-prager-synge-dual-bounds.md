+++
title = "Two-Sided Energy Bounds in Electrostatics"
date = 2026-11-22
description = "Why standard finite-element capacitance solves always overestimate stored energy, how local Raviart–Thomas equilibration adds a strict lower bound, and why singular metal edges use a separate lane."

[extra]
note_number = "01"
crates = "femcore::rt · nyx-dfs::electro"
reading_time = "8 min"
+++

When a standard finite-element solver computes the capacitance matrix of a planar superconducting chip, the answer looks smooth and symmetric—but you do not immediately know whether mesh error leaves it `0.5%` high or `10%` high.

Standard Lagrange elements solve for scalar electric potentials $V\_h \in H^1(\Omega)$ that match terminal voltages exactly. By Thomson's minimum-energy theorem, any approximate potential in that space stores strictly more electrostatic energy than the exact solution. Every self-capacitance entry on the diagonal is therefore an upper bound. Refining the mesh pulls the answer down toward truth, but only a complementary flux solve tells you how tight the bracket really is.{% <sidenote id="sn-thomson" label="1"> %}In multi-conductor layouts, cross-capacitance terms require a Loewner matrix bound instead of a simple scalar interval because subtracting large electrode capacitances amplifies relative error.{% </sidenote> %}

To provide error bars on every capacitance solve, `femcore::rt` pairs each primal potential $V\_h^{(j)}$ with a locally equilibrated $H(\mathrm{div}; \Omega)$ displacement field $\tilde{\mathbf{D}}^{(j)} \in \mathrm{RT}\_{p-1}$. Together they sandwich the exact Maxwell capacitance matrix from below and above:

$$
C^{\mathrm{low}} \preceq C^{\mathrm{exact}} \preceq C^{\mathrm{up}}
$$

## Solving Local Half-Stars Around Metal Sheets

A divergence-free flux field $\tilde{\mathbf{D}}^{(j)}$ matching the far-field Robin boundary condition $\tilde{\mathbf{D}}^{(j)} \cdot \mathbf{n} = \alpha V\_h^{(j)}$ yields a guaranteed **lower bound** on stored electrostatic energy. Instead of solving a costly global saddle-point system, `equilibrate_electro_flux_bounds` visits one mesh vertex patch at a time and solves a tiny local problem using the Braess–Schöberl construction.

Zero-thickness metallic traces need special care. While potential gradient tangential to a sheet stays continuous across it, the normal displacement flux $\mathbf{D} \cdot \mathbf{n}$ jumps sharply between top and bottom faces. Forcing normal flux continuity across a metal conductor would break the lower bound. Whenever a vertex lies on an interior conductive sheet, the equilibration code splits its patch into upper and lower **half-stars** and solves each side separately, keeping the physical normal flux jump intact while holding bulk divergence near machine zero.

{% <callout title="Local Raviart–Thomas Spaces" kind="note"> %}
In 2D, `RT0` uses `3` edge degrees of freedom (`DOFs`) per triangle and `RT1` uses `8` DOFs (`6` edge fluxes plus `2` interior bubbles). In 3D, tetrahedra use `4` DOFs (`RT0`) or `15` DOFs (`RT1`), mapped from the reference cell via the contravariant Piola transform $\frac{1}{|\det J|} J \hat{\phi}$.
{% </callout> %}

## Turning Two Energies Into an Entrywise Bracket

With both a primal potential $V\_h^{(j)}$ and an equilibrated flux $\tilde{\mathbf{D}}^{(j)}$ for every terminal $j$, two small $M \times M$ conductor matrices bound every entry:

$$
W^{\mathrm{flux}}\_{ij} = \int\_\Omega \tilde{\mathbf{D}}^{(i)} \cdot \varepsilon^{-1} \tilde{\mathbf{D}}^{(j)}\, d\Omega + \int\_{\Gamma\_\infty} \alpha^{-1} \left(\tilde{\mathbf{D}}^{(i)} \cdot \mathbf{n}\right)\left(\tilde{\mathbf{D}}^{(j)} \cdot \mathbf{n}\right) dS
$$

$$
Q\_{ij} = -\int\_\Omega \nabla V\_h^{(i)} \cdot \tilde{\mathbf{D}}^{(j)}\, d\Omega + \int\_{\Gamma\_\infty} V\_h^{(i)} \left(\tilde{\mathbf{D}}^{(j)} \cdot \mathbf{n}\right) dS
$$

By Cauchy–Schwarz on the pairing $Q$, $C^{\mathrm{low}} = Q (W^{\mathrm{flux}})^+ Q^T$ defines the rigorous lower matrix bound. Reporting the midpoint $C^{\mathrm{mid}} = \frac{1}{2}(C^{\mathrm{up}} + C^{\mathrm{low}})$ bounds every off-diagonal and diagonal entry cleanly:

$$
\left| C^{\mathrm{mid}}\_{ij} - C^{\mathrm{exact}}\_{ij} \right| \le \frac{1}{2}\sqrt{\left(C^{\mathrm{up}}\_{ii} - C^{\mathrm{low}}\_{ii}\right)\left(C^{\mathrm{up}}\_{jj} - C^{\mathrm{low}}\_{jj}\right)}
$$

At the element level, the Prager–Synge mismatch $\left\| \varepsilon^{-1/2}(\tilde{\mathbf{D}} - \mathbf{D}\_h) \right\|\_{L^2(T)}^2$ pinpoints exactly which trace corners and coupler gaps need adaptive refinement next.{% <sidenote id="sn-epistemic" label="2"> %}Because this interval measures numerical discretisation error rather than random lab noise, ASME V&V 20 checks keep its half-width separate from aleatoric uncertainties such as etch variation.{% </sidenote> %}

## Why Quarter-Point Singular Cells Live in a Separate Lane

Near the sharp edge of a zero-thickness trace, the electric field diverges as $r^{-1/2}$. Barsoum quarter-point grading slides quadratic mid-edge nodes towards the trace rim so the element mapping itself reproduces that $r^{-1/2}$ behaviour without packing tiny triangles everywhere.

The catch is Jacobian degeneracy: right on the collapsed rim vertex, $\det J \to 0$. Because the contravariant Piola transform divides by $|\det J|$, Raviart–Thomas flux reconstruction would blow up on quarter-point cells. To prevent silent failure, `nyx` keeps both features isolated: quarter-point meshes skip dual equilibration and use collapsed-quadrature primal integration instead.

## What Happened Against Ansys Q3D

Across the SQuADDS cQED benchmark suite, both lanes excelled in complementary ways:

- Goal-oriented `amr_ps` with `flux_bounds` enclosed **`68 / 69` (`98.6%`)** of Ansys Q3D capacitance entries (`100%` across `NCap`, `CapNInterdigitalTee`, and `GenIDC`).
- Quarter-point `P2` meshes with `AF-3` spherical-harmonic far-field boundaries matched Q3D to **`1.11%`** unweighted median self error (**`1.04%`** Horvitz–Thompson weighted, `1.369 fF` MAE) across `60/60` `S1.1–S1.3` devices, with **`0.000e+00`** drift between `1` and `8` threads. Note that `squadds_bench` disables `FR-11` (`200 nm` thickness correction) whenever `quarter_point` is active, so those `qp_graded` runs model zero-thickness sheets.

{% <solver_log cmd="cargo test --release -p nyx-engine --test validation_cqed_cross_code"> %}
coax_cylinder_electrostatic (a=10 um, b=30 um, L=100 um, eps_r=11.7):
  exact C_coax = 5.924750e-14 F
  Prager-Synge [C_low, C_up] brackets exact value with deterministic delta_ep
  dfs::electro NYX_THREADS=1 vs NYX_THREADS=8 max rel drift: 0.000e+00 (bitwise exact)
{% </solver_log> %}

On dense `200–300 nm` finger fillets inside `2–3 µm` gaps (`S1.4` `GenIDC`), baseline `9480093a` volumetric meshing hit Ruppert Steiner limits (`365.6%` error). Switching to the 3-layer Green's-function solver `planar_bem` removes the airbox mesh and solves `S1.4` **`76×` faster** (`1.03 s`) at `4.04%` median self error (`+86%..+112%` `ground_to_ground` bias from its infinite-wafer model), while `FR-28` (`ADR 0126`) fixed the volumetric narrow-gap lock in CI (`bug4`). Full tables and plates live on the [Electrostatics Benchmark report](@/benchmarks/01-squadds-electrostatics-and-capacitance.md).
