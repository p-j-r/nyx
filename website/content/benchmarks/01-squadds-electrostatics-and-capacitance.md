+++
title = "SQuADDS Electrostatics & Capacitance Parity"
date = 2026-11-30
weight = 1
slug = "squadds-electrostatics-capacitance"
description = "Comparing nyx 3D electrostatics and planar BEM against Ansys Q3D, FasterCap (QCap), and exact 200 nm CPW references—including where volumetric meshing locked and what was fixed."

[extra]
kicker = "BENCHMARK 01 · ELECTROSTATICS & CAPACITANCE"
suite_tag = "Suite 1 (100) · Ref.0 (32) · AF Ablation (84) · Live C0.1/C0.2"
baseline = "9480093a + v0.2+ live checks"
tags = "S1.1–S1.4 vs Q3D · Ref.0 QCap · Prager–Synge · planar_bem · C0.1/C0.2"
math = true
+++

Capacitor design in superconducting circuits needs sub-percent capacitance accuracy across very different aspect ratios: millimetre resonator pads separated by 2 micrometre slots and 200 nanometre thick metal films. This report tests how closely `nyx-dfs` matches commercial Ansys Q3D and open-source FasterCap (`QCap`) across `100` stratified SQuADDS designs, `32` GDSII layouts, `84` solver ablation runs, and live calibrated finite-thickness checks.

On standard transmon and coupling capacitors (`S1.1–S1.3`, `60/60`), quadratic quarter-point Finite Element Method (`FEM`) sheets reach a **`1.11%`** unweighted median self-capacitance error (`1.04%` Horvitz–Thompson weighted). On dense interdigital fingers (`S1.4`, `40/40`), narrow-gap triangle locking broke the frozen `9480093a` baseline (`365.6%`), while the 3-layer Green's-function Boundary Element Method solver (`planar_bem`) reached **`4.04%`** in **`1.03 s`** and `FR-28` (`ADR 0126`) fixed the volumetric mesher regression in CI.

{{ <plate src="figures/bench_squadds_cap_parity.png" number="PLATE B1" alt="Four-panel chart comparing SQuADDS Q3D and FasterCap capacitance parity, electrostatics formulation Pareto frontier, live v0.2.0 C0.1 200 nm CPW error versus slot gap, and live v0.2.0 C0.2 open-boundary convergence" caption="Capacitance parity across the 9480093a SQuADDS baseline (a–b) and live v0.2.0 C0.1/C0.2 checks (c–d). On S1.1–S1.3 (60/60), P2 quarter-point sheets reach 1.11% unweighted (1.04% HT) self median. S1.4 volumetric Steiner locking (365.6%) is bypassed by 3-layer planar_bem (4.04% in 1.03 s) and fixed in volumetric FEM by FR-28 in CI." meta="Suite 1 · Ref.0 QCap · AF-1..6 · Live C0.1/C0.2" /> }}

## 1. Suite 1 & FasterCap (`QCap`) Baseline Results (`9480093a`)

All `100/100` SQuADDS Suite 1 geometries (`S1.1–S1.4`) ran in `dfs::electrostatic` with `qp_graded` (`order = 2`, `AF-2` quarter-point singular rim grading, corner grading, `AF-3` spherical-harmonic `far_field(l=2)`, and `gap_cells = 1.05`).

**Important modelling detail:** In `crates/nyx-engine/examples/squadds_bench/electro.rs:606`, `squadds_bench` skips the `FR-11` edge-thickness model whenever `quarter_point` is active, because singular quarter-point Jacobians ($\det J \to 0$ on metal rims) cannot pair safely with analytical perimeter fringe integrals ($I\_{\text{edge}}$). As a result, `S1.1–S1.4` `qp_graded` compares **zero-thickness P2 sheets** against Ansys Q3D models that include `200 nm` thick metal.

<div class="table-wrap" role="region" aria-label="Suite 1 and Ref.0 QCap electrostatics parity" tabindex="0">
<table class="data-table data-table--compact" aria-label="Suite 1 and Ref.0 QCap electrostatics parity">
  <thead>
    <tr>
      <th scope="col">Stratum / Dataset</th>
      <th scope="col"><code>n_ok/n</code></th>
      <th scope="col">Self Med</th>
      <th scope="col">HT Self [95% CI]</th>
      <th scope="col">Mut Med</th>
      <th scope="col">HT Mut [95% CI]</th>
      <th scope="col"><code>p95</code></th>
      <th scope="col">MAE / RMSE (fF)</th>
      <th scope="col">Signed</th>
      <th scope="col">Wall / Commit</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><strong><code>S1.1</code> TransmonCross</strong></td>
      <td class="tabular"><code>35/35</code></td>
      <td class="tabular"><strong><code>1.53%</code></strong></td>
      <td class="tabular"><code>1.52% [1.22, 1.99]</code></td>
      <td class="tabular"><code>3.08%</code></td>
      <td class="tabular"><code>3.08% [0.97, 3.32]</code></td>
      <td class="tabular"><code>4.05%</code></td>
      <td class="tabular"><code>2.132 / 2.759</code></td>
      <td class="tabular"><code>-0.82%</code></td>
      <td class="tabular"><code>164.7s / 2.71 GiB</code></td>
    </tr>
    <tr>
      <td><strong><code>S1.2</code> NCap</strong></td>
      <td class="tabular"><code>13/13</code></td>
      <td class="tabular"><strong><code>0.67%</code></strong></td>
      <td class="tabular"><strong><code>0.62% [0.47, 0.91]</code></strong></td>
      <td class="tabular"><code>6.16%</code></td>
      <td class="tabular"><code>3.74% [3.15, 6.85]</code></td>
      <td class="tabular"><code>6.62%</code></td>
      <td class="tabular"><code>0.462 / 0.650</code></td>
      <td class="tabular"><code>+0.49%</code></td>
      <td class="tabular"><code>133.0s / 1.83 GiB</code></td>
    </tr>
    <tr>
      <td><strong><code>S1.3</code> CapNInterdigitalTee</strong></td>
      <td class="tabular"><code>12/12</code></td>
      <td class="tabular"><strong><code>0.59%</code></strong></td>
      <td class="tabular"><strong><code>0.58% [0.39, 0.81]</code></strong></td>
      <td class="tabular"><code>4.94%</code></td>
      <td class="tabular"><code>5.13% [4.53, 9.44]</code></td>
      <td class="tabular"><code>6.08%</code></td>
      <td class="tabular"><code>0.495 / 0.669</code></td>
      <td class="tabular"><code>+0.49%</code></td>
      <td class="tabular"><code>154.6s / 1.84 GiB</code></td>
    </tr>
    <tr>
      <td><strong>Combined <code>S1.1–S1.3</code></strong></td>
      <td class="tabular"><strong><code>60/60</code></strong></td>
      <td class="tabular"><strong><code>1.11%</code></strong></td>
      <td class="tabular"><strong><code>1.04% [0.78, 1.35]</code></strong></td>
      <td class="tabular"><code>3.25%</code></td>
      <td class="tabular"><code>3.32% [3.08, 4.59]</code></td>
      <td class="tabular"><code>4.58%</code></td>
      <td class="tabular"><code>1.369 / 2.074</code></td>
      <td class="tabular"><code>-0.06%</code></td>
      <td class="tabular"><code>163.0s / 2.71 GiB</code></td>
    </tr>
    <tr>
      <td><code>S1.4</code> GenIDC (<code>qp_graded</code>)</td>
      <td class="tabular"><code>40/40</code></td>
      <td class="tabular"><code>365.63%</code></td>
      <td class="tabular"><code>362.08% [316, 405]</code></td>
      <td class="tabular"><code>732.49%</code></td>
      <td class="tabular"><code>673.78% [494, 823]</code></td>
      <td class="tabular"><code>824.70%</code></td>
      <td class="tabular"><code>55.40 / 64.39</code></td>
      <td class="tabular"><code>-65.21%</code></td>
      <td class="tabular"><code>68.5s / 1.69 GiB</code></td>
    </tr>
    <tr>
      <td><strong>All <code>S1.1–S1.4</code> (<code>n=100</code>)</strong></td>
      <td class="tabular"><code>100/100</code></td>
      <td class="tabular"><code>2.57%</code></td>
      <td class="tabular"><code>322.66% [277, 387]</code></td>
      <td class="tabular"><code>6.35%</code></td>
      <td class="tabular"><code>633.31% [471, 781]</code></td>
      <td class="tabular"><code>691.10%</code></td>
      <td class="tabular"><code>24.32 / 41.99</code></td>
      <td class="tabular"><code>-0.06%</code></td>
      <td class="tabular"><code>125.4s / 2.71 GiB</code></td>
    </tr>
    <tr>
      <td><code>Ref.0 QCap</code> (<code>gds_import</code>)</td>
      <td class="tabular"><code>29/32</code></td>
      <td class="tabular"><code>104.59%</code></td>
      <td class="tabular"><code>inf</code> (<code>3</code> <code>oom</code>)</td>
      <td class="tabular"><code>113.42%</code></td>
      <td class="tabular"><code>inf</code></td>
      <td class="tabular"><code>578.8%</code></td>
      <td class="tabular"><code>66.66 / &mdash;</code></td>
      <td class="tabular">&mdash;</td>
      <td class="tabular"><code>57.1s / 2.60 GiB</code></td>
    </tr>
  </tbody>
</table>
</div>

### Why `S1.4` Drives the Weighted Error — and What Happened on `9480093a`

Horvitz–Thompson (`HT`) weighting scales each test by how many designs exist in that `SQuADDS_DB` family. Because `S1.4` (`GenIDC`) covers `16,592` database rows (`stratum_weight = 414.8`), it carries far more weight than `S1.1` (`1,934` rows, `55.3`), `S1.2` (`232` rows, `17.8`), or `S1.3` (`222` rows, `18.5`).

On `9480093a`, `S1.4` finger tips had tiny `200–314 nm` arc chords next to `2–4 µm` interdigital gaps. Ruppert 2D mesh refinement hit its `max_steiner_multiplier` limit inside `sheet3d` and left single-prism triangles spanning entire gaps (`Core Bug 4`). Those locked triangles stiffened the field and inflated capacitance by `365.6%–732.5%` (which also caused the `104.59%` error and `3/32` memory refusals in `Ref.0 QCap`). Individually, `S1.2` (`0.62% HT`) and `S1.3` (`0.58% HT`) already beat the Gate `G2` `0.90%` self-capacitance limit on `9480093a`, and `FR-28` (`bug4_sheet3d_narrow_gap_steiner_locking`) now passes in CI.

## 2. Solver Formulation Ablation (`84` Stratified Runs)

To separate meshing, singular rim accuracy, and far-field boundary choices, we ran six electrostatics formulations plus `planar_bem` across `12` stratified designs (`9` from `S1.1–S1.3` and `3` from `S1.4`):

<div class="table-wrap" role="region" aria-label="Electrostatics AF ablation and Prager-Synge bounds" tabindex="0">
<table class="data-table data-table--compact" aria-label="Electrostatics AF ablation and Prager-Synge bounds">
  <thead>
    <tr>
      <th scope="col">Ablation Mode</th>
      <th scope="col"><code>S1.1–3 ok</code></th>
      <th scope="col"><code>S1.1–3</code> Self</th>
      <th scope="col"><code>S1.1–3</code> Mut</th>
      <th scope="col"><code>p95 / MAE</code></th>
      <th scope="col"><code>S1.4</code> Self</th>
      <th scope="col">Wall (<code>S1.1–3 / S1.4</code>)</th>
      <th scope="col">Key Finding</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><strong><code>qp_graded</code> (<code>AF-2</code>+<code>AF-3</code>)</strong></td>
      <td class="tabular"><code>9/9</code></td>
      <td class="tabular"><strong><code>0.80%</code></strong></td>
      <td class="tabular"><code>2.90%</code></td>
      <td class="tabular"><code>4.25% / 0.91 fF</code></td>
      <td class="tabular"><code>423.59%</code></td>
      <td class="tabular"><code>134.6 / 19.6 s</code></td>
      <td><code>10&times;</code> more accurate than ungraded <code>far_field</code>; passes <code>G2</code> self target on <code>S1.1–S1.3</code></td>
    </tr>
    <tr>
      <td><strong><code>amr_ps</code> (<code>AF-1</code>+<code>AF-4</code>)</strong></td>
      <td class="tabular"><code>9/9</code></td>
      <td class="tabular"><code>2.73%</code></td>
      <td class="tabular"><strong><code>2.45%</code></strong></td>
      <td class="tabular"><code>50.92% / 10.2 fF</code></td>
      <td class="tabular"><code>136.27%</code></td>
      <td class="tabular"><code>156.8 / 104.0 s</code></td>
      <td>$H(\mathrm{div})$ <code>flux_bounds="midpoint"</code> brackets <strong><code>68/69</code> (<code>98.6%</code>)</strong> of Q3D entries (<code>100%</code> on <code>S1.2–S1.4</code>)</td>
    </tr>
    <tr>
      <td><code>g2_dual_box</code> (<code>Mode G2</code>)</td>
      <td class="tabular"><code>8/9</code></td>
      <td class="tabular"><code>5.72%</code></td>
      <td class="tabular"><code>13.55%</code></td>
      <td class="tabular"><code>17.67% / 3.12 fF</code></td>
      <td class="tabular"><code>385.71%</code></td>
      <td class="tabular"><code>54.8 / 9.1 s</code></td>
      <td><code>1/9</code> (<code>s1_1_p2_00_r0148</code>) non-M-matrix <code>1/R</code> overshoot (<code>offdiag_pos = 3.75e-3</code>)</td>
    </tr>
    <tr>
      <td><strong><code>planar_bem</code> (<code>QFR-4</code>)</strong></td>
      <td class="tabular"><code>9/9</code></td>
      <td class="tabular"><code>7.24%</code></td>
      <td class="tabular"><code>6.79%</code></td>
      <td class="tabular"><code>73.29%* / 14.3 fF</code></td>
      <td class="tabular"><strong><code>4.04%</code></strong></td>
      <td class="tabular"><strong><code>2.1 / 1.0 s</code></strong></td>
      <td><code>76&times;</code> faster; solves <code>S1.4</code> narrow gaps to <strong><code>4.04%</code></strong> self / <code>7.68%</code> mutual in <code>1.03 s</code> (*infinite wafer inflates <code>C_gg</code> <code>+86%..+112%</code>)</td>
    </tr>
    <tr>
      <td><code>far_field</code> (<code>AF-3</code> raw)</td>
      <td class="tabular"><code>9/9</code></td>
      <td class="tabular"><code>7.85%</code></td>
      <td class="tabular"><code>22.52%</code></td>
      <td class="tabular"><code>24.72% / 5.06 fF</code></td>
      <td class="tabular"><code>385.39%</code></td>
      <td class="tabular"><code>31.0 / 5.3 s</code></td>
      <td>Exact single-solve outer BC (<code>0/249</code> M-matrix violations), needs <code>AF-2</code> edge grading</td>
    </tr>
    <tr>
      <td><code>thick_conformal</code> (<code>AF-6</code>)</td>
      <td class="tabular"><code>9/9</code></td>
      <td class="tabular"><code>8.92%</code></td>
      <td class="tabular"><code>25.77%</code></td>
      <td class="tabular"><code>27.48% / 5.65 fF</code></td>
      <td class="tabular"><code>385.39%</code></td>
      <td class="tabular"><code>30.2 / 5.3 s</code></td>
      <td>Explicit <code>200 nm</code> metal slab without <code>AF-2</code> quarter-point edge singularity grading</td>
    </tr>
  </tbody>
</table>
</div>

## 3. Live Finite-Thickness & Open-Boundary Calibration (`C0.1`, `C0.2`, BEM vs. FEM)

Running `squadds_bench calibrate --which all` and `validation_cqed_cross_code` directly in CI checks two physical edge cases: capturing `200 nm` metal thickness across narrow `2–20 µm` coplanar waveguide (`CPW`) gaps (`C0.1`), and cutting airbox truncation error on open chips (`C0.2`).

<div class="table-wrap" role="region" aria-label="Live C0.1 200 nm CPW finite thickness calibration" tabindex="0">
<table class="data-table" aria-label="Live C0.1 200 nm CPW finite thickness calibration">
  <thead>
    <tr>
      <th scope="col">Slot Gap <code>s</code> (&micro;m)</th>
      <th scope="col">Exact 2D 200 nm (pF/m)</th>
      <th scope="col">Zero-Thick 3D Err</th>
      <th scope="col"><code>FR-11</code> Default Err</th>
      <th scope="col"><code>FR-11</code> Calibrated Err</th>
      <th scope="col"><code>AF-6</code> Conformal Err</th>
    </tr>
  </thead>
  <tbody>
    <tr><td><code>2.0</code></td><td><code>229.446</code></td><td><code>1.587%</code></td><td><code>0.559%</code></td><td><strong><code>0.039%</code></strong></td><td><code>0.812%</code></td></tr>
    <tr><td><code>4.0</code></td><td><code>188.472</code></td><td><code>1.003%</code></td><td><code>0.315%</code></td><td><strong><code>0.121%</code></strong></td><td><code>0.402%</code></td></tr>
    <tr><td><code>6.0</code></td><td><code>167.725</code></td><td><code>0.600%</code></td><td><code>0.042%</code></td><td><strong><code>0.039%</code></strong></td><td><code>0.141%</code></td></tr>
    <tr><td><code>10.0</code></td><td><code>144.666</code></td><td><code>0.458%</code></td><td><code>0.024%</code></td><td><strong><code>0.024%</code></strong></td><td><code>0.105%</code></td></tr>
    <tr><td><code>14.0</code></td><td><code>131.682</code></td><td><code>0.293%</code></td><td><code>0.081%</code></td><td><strong><code>0.051%</code></strong></td><td><code>0.006%</code></td></tr>
    <tr><td><code>20.0</code></td><td><code>120.163</code></td><td><code>0.239%</code></td><td><code>0.085%</code></td><td><strong><code>0.036%</code></strong></td><td><code>0.019%</code></td></tr>
    <tr>
      <td><strong>Max (<code>2..20 µm</code>)</strong></td>
      <td>&mdash;</td>
      <td><code>1.587%</code></td>
      <td><code>0.559%</code></td>
      <td><strong><code>0.121%</code> (&le; 0.30% PASS)</strong></td>
      <td><code>0.812%</code></td>
    </tr>
  </tbody>
</table>
</div>

Notice that calibrated `FR-11` (`0.121%` max error across `2–20 µm`) passes the `0.30%` Gate `G0` target cleanly, whereas default uncalibrated `FR-11` (`0.559%`) and explicit `AF-6` conformal slabs (`0.812%`) sit above `0.30%` at the tightest `s = 2 µm` gap.

<div class="table-wrap" role="region" aria-label="Live C0.2 open boundary and validation_cqed_cross_code ASME VV20 results" tabindex="0">
<table class="data-table" aria-label="Live C0.2 open boundary and validation_cqed_cross_code ASME VV20 results">
  <thead>
    <tr>
      <th scope="col">Live CI Check</th>
      <th scope="col">Observable</th>
      <th scope="col">Predicted <code>S</code></th>
      <th scope="col">Reference <code>D</code></th>
      <th scope="col">Rel. Error</th>
      <th scope="col">Status / Note</th>
    </tr>
  </thead>
  <tbody>
    <tr><td><code>C0.2 dirichlet_P_0.6L</code></td><td><code>C<sub>gg</sub> / C<sub>xx</sub></code></td><td><code>158.857 / 55.705 fF</code></td><td><code>122.317 / 55.688 fF</code></td><td><code>29.87% / 0.030%</code></td><td>Artificial box wall inflates <code>C<sub>gg</sub></code></td></tr>
    <tr><td><code>C0.2 dirichlet_P_2.4L</code></td><td><code>C<sub>gg</sub> / C<sub>xx</sub></code></td><td><code>132.258 / 55.695 fF</code></td><td><code>122.317 / 55.688 fF</code></td><td><code>8.13% / 0.012%</code></td><td>Even at <code>2.4L</code> (<code>354k</code> DOFs), <code>C<sub>gg</sub></code> is <code>8.1%</code> high</td></tr>
    <tr><td><code>C0.2 mode_g2 (0.6/1.2L)</code></td><td><code>C<sub>gg</sub> / C<sub>xx</sub></code></td><td><code>109.684 / 55.694 fF</code></td><td><code>122.317 / 55.688 fF</code></td><td><code>10.33% / 0.010%</code></td><td>Two-solve <code>1/R</code> fit overshoots <code>C<sub>gg</sub></code></td></tr>
    <tr><td><code>C0.2 af3_far_field (0.6L)</code></td><td><code>C<sub>gg</sub> / C<sub>xx</sub></code></td><td><strong><code>121.986 / 55.679 fF</code></strong></td><td><code>122.317 / 55.688 fF</code></td><td><strong><code>0.271% / 0.016%</code></strong></td><td>Single-solve <code>l=2</code>; <code>26.08 s</code> vs <code>56.03 s</code></td></tr>
    <tr><td><code>pocket_ec_bem_vs_fem</code></td><td><code>E<sub>C</sub></code> (3D FEM vs BEM)</td><td><code>1.003357 GHz</code></td><td><code>1.006045 GHz</code></td><td><strong><code>0.2672%</code></strong></td><td>ASME V&amp;V 20 PASS; PS brackets <code>[0.9314, 1.0881]</code> GHz</td></tr>
    <tr><td><code>pocket_c_ab_bem_vs_fem</code></td><td><code>C<sub>AB</sub></code> (3D FEM vs BEM)</td><td><code>7.72721 fF</code></td><td><code>7.69213 fF</code></td><td><strong><code>0.4561%</code></strong></td><td>ASME V&amp;V 20 PASS; PS brackets <code>[6.9735, 8.4793]</code> fF</td></tr>
    <tr><td><code>squadds_0554_ec</code></td><td>Q3D Eq. (17) <code>E<sub>C</sub></code></td><td><code>110.3047 MHz</code></td><td><code>110.3053 MHz</code></td><td><code>0.0006%</code></td><td>Algebraic reduction from frozen <code>3&times;3</code> Q3D matrix (PASS)</td></tr>
  </tbody>
</table>
</div>

{% <callout title="Upstream SQuADDS_DB Defect: Duplicate cross_to_cross Column" kind="limit"> %}
When ingesting `SQuADDS/SQuADDS_DB` (commit `0e25705f54c343fb96571ff15b6fd8375ca899aa`), we found that **all `1,934 / 1,934` rows** in `qubit-TransmonCross-cap_matrix.json` store `cross_to_cross == cross_to_ground` identically to 16 decimal digits (`max |cross_to_cross - cross_to_ground| = 0.0 fF`). Because `cross_to_claw` and free-space self terms are omitted, Maxwell row sums undercount $C\_{\Sigma}$ by `-4.2%` (`1.6–28 fF`). Our scoring script excludes that corrupted column from `S1.1` error averages while retaining all five valid columns (`cross_to_claw`, `cross_to_ground`, `claw_to_claw`, `claw_to_ground`, `ground_to_ground`). Separately, `electro.rs:784–797, 827–839` reconciles Maxwell (`-C_{ij}`) and SPICE mutual (`+C_{ij}`) sign conventions between `S1.1–S1.3` and `S1.4`.
{% </callout> %}
