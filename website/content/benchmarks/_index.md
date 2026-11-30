+++
title = "ASME V&V 20 & SQuADDS Benchmarks"
description = "Full numerical data, publication plates, live v0.2.0 calibration results, SQuADDS Q3D/HFSS/FasterCap/hardware parity, and a candid engineering audit of what passed, what failed, and what changed."
template = "benchmarks.html"
+++

Validation in `nyx` lives inside repeatable Rust integration tests (`crates/nyx-engine/tests/validation_*.rs`, `squadds_smoke.rs`, `squadds_engine_smoke.rs`, `fr25_33_e2e.rs`) backed by versioned JSON targets under `benchmarks/validation/*.json` and the pure-Rust benchmark driver `crates/nyx-engine/examples/squadds_bench.rs`. Rather than showing only headline medians, this page publishes the full dataset—including failing gates on the evaluated `9480093a` baseline, live `v0.2.0` post-fix verification runs, and every modelling discrepancy we found during audit.

## ASME V&V 20 Explicit `AND` Rule

Every CI validation target pairs an experimental or cross-code reference value $D$, input parameter uncertainty $u\_{\text{input}}$, reference uncertainty $u\_D$, tolerance ceiling $\mathrm{tol} = \mathrm{tol}\_{\mathrm{rel}} |D| + \mathrm{tol}\_{\mathrm{abs}}$, and coverage factor $k$ (typically $k = 2.0$). Numerical discretisation uncertainty $u\_{\text{num}}$ comes from two- or three-grid Roache Grid Convergence Index refinement. A target passes only when both conditions hold together:

$$|S - D| \le \mathrm{tol}\_{\mathrm{rel}} |D| + \mathrm{tol}\_{\mathrm{abs}} \qquad \text{AND} \qquad |S - D| \le k \sqrt{u\_{\text{num}}^2 + u\_{\text{input}}^2 + u\_D^2}$$

Where `nyx` supplies deterministic Prager–Synge complementary capacitance brackets $[S\_{\text{low}}, S\_{\text{up}}]$, the epistemic half-width $\delta\_{\text{ep}} = \frac{1}{2}(S\_{\text{up}} - S\_{\text{low}})$ is never folded into Gaussian variance; instead `verify_epistemic_vv20` checks $|S\_{\text{mid}} - D| \le \delta\_{\text{ep}} + k \sqrt{u\_{\text{input}}^2 + u\_D^2}$ and verifies strict enclosure $S\_{\text{low}} \le D \le S\_{\text{up}}$.

## 1. SQuADDS Evaluation Scope & Gate Summary (`9480093a` Baseline vs. `v0.2.0`)

The comprehensive 418-run campaign was executed on unmodified `nyx3` commit `9480093a` (deterministic sampling seed `SHA256("nyx-squadds-v2") = 4b4b6850...`, pinned upstream commits for `SQuADDS_DB`, `SQuADDS_PlanarCapacitance` / `QCap`, `WM1`, `MUNINN`, and `Dissipator`) without relaxing any gate threshold. Overall completion was `410/418` (`98.1%`), with `100.0%` completion across Phase 0 Smoke (`32/32`), Phase 1 Hardware (`30/30`), and Phase 2 Core (`164/164`) inside a `19.71 GiB` peak Windows commit ceiling.

**Important version note:** Since `9480093a`, fixes `FR-25..FR-33` (ADRs `0125–0127`) merged into `v0.2.0`. All five named core-bug regressions (`bug1`–`bug5`), `FR-30`/`FR-32`/`FR-33` E2E tests, and live `C0.1`–`C0.3` / `validation_cqed_cross_code` suites **now pass on `v0.2.0`**, while the full 418-run fleet sweep itself has **not** yet been re-run end-to-end on `v0.2.0`.

<div class="table-wrap" tabindex="0">
<table class="data-table" aria-label="Gate G0 to G3 scorecard on 9480093a baseline">
  <thead>
    <tr>
      <th scope="col">Gate</th>
      <th scope="col">Criterion</th>
      <th scope="col">Gate Threshold (<code>gate.rs</code> / Plan)</th>
      <th scope="col">Observed (<code>9480093a</code>)</th>
      <th scope="col"><code>9480093a</code></th>
      <th scope="col"><code>v0.2.0</code> CI Status</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>G0</code></td>
      <td>Smoke completion (<code>16</code> Electro + <code>16</code> EM), Peak RAM, <code>C0.1</code> &amp; <code>C0.3</code></td>
      <td><code>100%</code> (<code>32/32</code>); <code>&le; 20 GiB</code>; <code>C0.1 &le; 0.30%</code>; <code>C0.3 &Delta;&kappa; &le; 2.0%</code></td>
      <td><code>32/32</code>, <code>16.34 GiB</code> (<code>19.71 GiB</code> all <code>418</code>), <code>C0.1 = 0.278%</code> (<code>0.120%</code> cal), <code>C0.3 = 0.257%</code></td>
      <td><span class="status-badge status-badge--pass">PASS</span></td>
      <td><span class="status-badge status-badge--pass">LIVE PASS</span> (<code>C0.1 cal 0.121%</code>, <code>C0.3 0.133%</code>)</td>
    </tr>
    <tr>
      <td><code>G1</code></td>
      <td>Phase 1 hardware completion (<code>WM1</code>, <code>MUNINN</code>, <code>Dissipator</code>, <code>S2.3</code>)</td>
      <td><code>&ge; 98%</code> completion (core)</td>
      <td><code>30/30</code> Core (<code>100.0%</code>; <code>42/42</code> incl. diagnostics)</td>
      <td><span class="status-badge status-badge--pass">PASS</span></td>
      <td>Pending full P1 re-run</td>
    </tr>
    <tr>
      <td><code>G1</code></td>
      <td><code>S4.2 MUNINN</code> monotonic <code>T<sub>1</sub></code> ordering</td>
      <td><code>Ancilla &ge; Qubit &ge; Env</code></td>
      <td><code>12.82 ms &gt; 11.22 ms &gt; 8.19 ms</code> (<code>32 &gt; 31 &gt; 28 µs</code> cryo exp)</td>
      <td><span class="status-badge status-badge--pass">PASS</span></td>
      <td><code>FR-32</code> Hybrid TLS E2E passes</td>
    </tr>
    <tr>
      <td><code>G1</code></td>
      <td><code>S4.1 WM1</code> (<code>W2</code> BCS) RMSRE (<code>f<sub>r</sub> / &alpha; / g</code>)</td>
      <td><code>&le; 2.5% / &le; 4.0% / &le; 9.5%</code></td>
      <td><code>W2</code>: <code>9.83% / 27.35% / 53.18%</code> (<code>W1 PEC</code> <code>f<sub>r</sub> = 1.32%</code>)</td>
      <td><span class="status-badge status-badge--fail">FAIL</span></td>
      <td><code>FR-26 + FR-30</code> pass in CI; <code>WM1</code> re-run pending</td>
    </tr>
    <tr>
      <td><code>G1</code></td>
      <td>Unified <code>QubitCavity</code> max <code>|M1 &minus; M2/M3|</code></td>
      <td><code>f<sub>01</sub> &le; 0.30%</code>, <code>&alpha; &le; 2.00%</code>, <code>f<sub>r</sub> &le; 0.10%</code>, <code>&chi; &le; 4.00%</code></td>
      <td><code>M1&ndash;M2</code> <code>f<sub>01</sub>=0.012%</code>, <code>&alpha;=1.92%</code>; <code>1/12</code> coarse <code>M3</code> outlier (<code>200%</code>)</td>
      <td><span class="status-badge status-badge--fail">FAIL</span></td>
      <td>Smoke <code>M1/M2/M3</code> passes; <code>FR-33</code> BLR/AMS E2E passes</td>
    </tr>
    <tr>
      <td><code>G2</code></td>
      <td>Phase 2 Core completion (<code>100</code> S1 + <code>64</code> EM)</td>
      <td><code>&ge; 98%</code> (<code>gate.rs</code> checks <code>&ge; 99%</code>)</td>
      <td><code>164/164</code> (<code>100.0%</code>, zero crashes/timeouts)</td>
      <td><span class="status-badge status-badge--pass">PASS</span></td>
      <td>Pending full P2 re-run</td>
    </tr>
    <tr>
      <td><code>G2</code></td>
      <td>Suite 1 vs. Q3D HT-weighted Self / Mutual Med</td>
      <td>Self <code>&le; 0.90%</code>, Mut <code>&le; 1.20%</code>, <code>p95 &le; 3.80%</code>, MAE <code>&le; 0.40 fF</code></td>
      <td><code>S1.1&ndash;S1.4</code> HT: <code>322.66% / 633.31%</code> (<code>S1.1&ndash;S1.3</code> HT: <code>1.04% / 3.32%</code>; <code>S1.2/S1.3</code> <code>0.62%/0.58%</code>)</td>
      <td><span class="status-badge status-badge--fail">FAIL</span></td>
      <td><code>FR-28 bug4</code> Steiner lock passes in CI; S1.4 fleet re-run pending</td>
    </tr>
    <tr>
      <td><code>G2</code></td>
      <td>Suite 2 vs. HFSS HT-weighted <code>f<sub>r</sub></code> / <code>&kappa;</code> (<code>n=60</code>)</td>
      <td><code>f<sub>r</sub> &le; 1.00%</code>, <code>&kappa; &le; 8.00%</code> (<code>p95 &le; 2.2% / 18%</code>)</td>
      <td><code>f<sub>r</sub></code> HT Med <code>2.59%</code>, <code>&kappa;</code> HT Med <code>435.75%</code> (<code>hybrid</code>: <code>41.59%</code>)</td>
      <td><span class="status-badge status-badge--fail">FAIL</span></td>
      <td><code>FR-26 bug2</code> port-refinement passes in CI; S2 fleet re-run pending</td>
    </tr>
    <tr>
      <td><code>G3</code></td>
      <td>Algebraic invariants &amp; thread determinism (<code>1</code> vs <code>8</code>)</td>
      <td><code>0</code> invariant failures; rel drift <code>&lt; 1e-13</code></td>
      <td><code>0/164</code> core violations (<code>2/84</code> Ablation <code>G2</code>); <code>dfs 0.000e0</code> (<code>4/4</code>); <code>ems 3.59e-10..1.15e-7</code> (<code>0/4</code>)</td>
      <td><span class="status-badge status-badge--fail">FAIL</span></td>
      <td><code>FR-29 bug5</code> <code>ems</code> determinism <code>&lt; 1e-13</code> now PASSES in CI</td>
    </tr>
  </tbody>
</table>
</div>

## 2. Electrostatics &amp; Capacitance vs. Ansys Q3D and FasterCap

All `100/100` SQuADDS Suite 1 layouts (`S1.1–S1.4`) ran in `dfs::electrostatic` using `qp_graded` (`order = 2`, `AF-2` `quarter_point` singular rim grading + `corner_grading` + `AF-3` spherical-harmonic `far_field(l=2)` + `gap_cells = 1.05`). Because `electro.rs:606` skips `FR-11` whenever `quarter_point` is active (`det J &rarr; 0` on metal rims), those numbers compare zero-thickness P2 sheets against Ansys Q3D with `200 nm` metal.

{{ <plate src="figures/bench_squadds_cap_parity.png" number="PLATE B1" alt="Four-panel chart comparing SQuADDS Q3D and FasterCap capacitance parity, electrostatics formulation Pareto frontier, live v0.2.0 C0.1 200 nm CPW error versus slot gap, and live v0.2.0 C0.2 open-boundary convergence" caption="Capacitance validation across the 9480093a SQuADDS baseline (a–b) and live v0.2.0 C0.1/C0.2 calibrations (c–d). On S1.1–S1.3 (60/60), P2 quarter-point sheets reach 1.11% unweighted (1.04% HT) self median; S1.4 volumetric Steiner locking (365.6%) is bypassed by 3-layer planar_bem (4.04% in 1.03 s) and addressed in volumetric FEM by FR-28 in v0.2.0." meta="Suite 1 · Ref.0 QCap · AF-1..6 · Live v0.2.0 C0.1/C0.2" /> }}

### 2.1 Suite 1 (`S1.1–S1.4`) &amp; `Ref.0` (`QCap` / FasterCap) Core Parity (`9480093a`)

<div class="table-wrap" tabindex="0">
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

Why does `S1.4` dominate the Horvitz–Thompson (`HT`) combined median (`322.66%` HT vs. `2.57%` unweighted)? `S1.4` represents `16,592` rows in `SQuADDS_DB` (`stratum_weight = 414.8`), compared with `1,934` in `S1.1` (`55.3`), `232` in `S1.2` (`17.8`), and `222` in `S1.3` (`18.5`). On dense `200–314 nm` semicircular tip chords across `2–4 µm` interdigital gaps inside `sheet3d`, Ruppert 2D refinement hit `max_steiner_multiplier` and left single-prism cross-gap triangles (`Core Bug 4`), locking the field and inflating capacitance by `365.6%–732.5%` on `9480093a`. Individually, `S1.2` (`0.62% HT`) and `S1.3` (`0.58% HT`) clear the Gate `G2` `0.90%` self-capacitance ceiling.

### 2.2 `AF-1..AF-6` &amp; `planar_bem` Ablation (`12` Stratified Designs, `84` Runs)

<div class="table-wrap" tabindex="0">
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
      <th scope="col">Verified Finding</th>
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
      <td><code>10&times;</code> gain over ungraded <code>far_field</code>; passes <code>G2</code> self target on <code>S1.1–S1.3</code></td>
    </tr>
    <tr>
      <td><strong><code>amr_ps</code> (<code>AF-1</code>+<code>AF-4</code>)</strong></td>
      <td class="tabular"><code>9/9</code></td>
      <td class="tabular"><code>2.73%</code></td>
      <td class="tabular"><strong><code>2.45%</code></strong></td>
      <td class="tabular"><code>50.92% / 10.2 fF</code></td>
      <td class="tabular"><code>136.27%</code></td>
      <td class="tabular"><code>156.8 / 104.0 s</code></td>
      <td>H(div) <code>flux_bounds="midpoint"</code> brackets <strong><code>68/69</code> (<code>98.6%</code>)</strong> of Q3D entries (<code>100%</code> on <code>S1.2–S1.4</code>)</td>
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
      <td>Explicit <code>200 nm</code> slab without <code>AF-2</code> quarter-point edge singularity grading</td>
    </tr>
  </tbody>
</table>
</div>

### 2.3 Live `v0.2.0` Calibration (`C0.1`, `C0.2`, `C0.3`) &amp; ASME V&amp;V 20 Targets

Running `squadds_bench calibrate --which all` directly against `v0.2.0` verifies `C0.1` (`200 nm` finite-thickness CPW across `s in {2, 4, 6, 10, 14, 20} µm`), `C0.2` (open-boundary convergence vs. box padding), and `C0.3` (`CircuitRom` QEP vs. 2-port `ems::driven` Taubin fit):

<div class="table-wrap" tabindex="0">
<table class="data-table" aria-label="Live v0.2.0 C0.1 200 nm CPW finite thickness calibration">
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

<div class="table-wrap" tabindex="0">
<table class="data-table" aria-label="Live v0.2.0 C0.2 open boundary and validation_cqed_cross_code ASME VV20 results">
  <thead>
    <tr>
      <th scope="col">Check (<code>v0.2.0</code> Live)</th>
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
    <tr><td><code>C0.3 clt_hanger (45.6k tets)</code></td><td><code>f<sub>r</sub> / &kappa;</code></td><td><code>8.312144 GHz / 2.182 MHz</code></td><td><code>8.312143 GHz / 2.179 MHz</code></td><td><strong><code>0.000010% / 0.133%</code></strong></td><td>QEP (<code>2.84 s</code>) vs Driven Taubin (<code>6.25 s</code>) PASS</td></tr>
    <tr><td><code>pocket_ec_bem_vs_fem</code></td><td><code>E<sub>C</sub></code> (3D FEM vs BEM)</td><td><code>1.003357 GHz</code></td><td><code>1.006045 GHz</code></td><td><strong><code>0.2672%</code></strong></td><td>ASME V&amp;V 20 PASS; PS brackets <code>[0.9314, 1.0881]</code> GHz</td></tr>
    <tr><td><code>pocket_c_ab_bem_vs_fem</code></td><td><code>C<sub>AB</sub></code> (3D FEM vs BEM)</td><td><code>7.72721 fF</code></td><td><code>7.69213 fF</code></td><td><strong><code>0.4561%</code></strong></td><td>ASME V&amp;V 20 PASS; PS brackets <code>[6.9735, 8.4793]</code> fF</td></tr>
    <tr><td><code>squadds_0554_ec</code></td><td>Q3D Eq. (17) <code>E<sub>C</sub></code></td><td><code>110.3047 MHz</code></td><td><code>110.3053 MHz</code></td><td><code>0.0006%</code></td><td>Algebraic reduction from frozen <code>3&times;3</code> Q3D matrix (PASS)</td></tr>
  </tbody>
</table>
</div>

{% <callout title="Upstream SQuADDS_DB Defect: Corrupted TransmonCross cross_to_cross Column" kind="warning"> %}
During dataset ingestion across `SQuADDS/SQuADDS_DB` (commit `0e25705f54c343fb96571ff15b6fd8375ca899aa`), we discovered that **100% (`1,934 / 1,934` rows)** of `qubit-TransmonCross-cap_matrix.json` store `cross_to_cross == cross_to_ground` identically to 16 decimal digits (`max |cross_to_cross - cross_to_ground| = 0.0 fF`), omitting `cross_to_claw` and free-space self terms so Maxwell row sums undercount $C\_{\Sigma}$ by `-4.2%` (`1.6–28 fF`). Per protocol, the corrupted column was excluded from `S1.1` error aggregation (retaining the 5 valid columns: `cross_to_claw`, `cross_to_ground`, `claw_to_claw`, `claw_to_ground`, `ground_to_ground`). Separately, `electro.rs:784–797, 827–839` reconciles Maxwell (`-C_{ij}`) vs. SPICE mutual (`+C_{ij}`) sign conventions between `S1.1–S1.3` and `S1.4`.
{% </callout> %}

## 3. Electromagnetic Resonators, Airbridges &amp; Cryogenic Hardware

All `88/88` runs in `suite_em_core.jsonl` and `30/30` Core runs in Phase 1 hardware (`42/42` incl. diagnostics) completed on `9480093a` with zero solver crashes and zero algebraic invariant violations (`<= 19.71 GiB`). Because `Core Bug 2` previously stalled `krylov_schur` whenever mesh refinement touched a `rank1` lumped port or junction sheet, every `9480093a` EM chip had to freeze a `30 µm` unrefined box around `port_in`, `port_out`, and `jj_sheet` (`163/163` workaround).

{{ <plate src="figures/bench_squadds_em_hardware.png" number="PLATE B2" alt="Four-panel electromagnetic and cryogenic hardware benchmark plate covering Suite 2 resonators vs HFSS, S4.1 WM1 6-qubit readout parity, S3.4 airbridge shift and MUNINN coherence ranking, and 4-way QubitCavity equivalence" caption="Electromagnetic and hardware parity on 9480093a plus live C0.3: (a) unrefined port boxes inflate S2.2 NCap kappa to 439% whereas hybrid electrostatic C_c cuts kappa 10.4x to 42.4%; (b) WM1 W1 etch-biased PEC matches cryo measurements to 1.32% RMSRE vs 3.0% HFSS; (c) S3.4 airbridges pull f_r at -7.16 MHz/bridge and MUNINN matches experimental T_1 ordering despite ~350x P1 edge smoothing; (d) 4-way QubitCavity equivalence satisfies the TRK sum rule to 1.000000000000 ± 2.7e-10." meta="Suite 2 · S3.4 · S4.1 WM1 · S4.2 MUNINN · S2.3+S3.2 QubitCavity" /> }}

### 3.1 Suite 2 (`S2.1`, `S2.2`) &amp; `S3.4` 3D CPW Airbridges (`9480093a`)

<div class="table-wrap" tabindex="0">
<table class="data-table" aria-label="Suite 2 resonator benchmarks against Ansys HFSS">
  <thead>
    <tr>
      <th scope="col">Suite / Formulation</th>
      <th scope="col"><code>n_ok / n</code></th>
      <th scope="col"><code>f<sub>r</sub></code> Med</th>
      <th scope="col">HT <code>f<sub>r</sub></code> Med [95% CI]</th>
      <th scope="col"><code>f<sub>r</sub> p95</code></th>
      <th scope="col"><code>&kappa;</code> Med</th>
      <th scope="col">HT <code>&kappa;</code> Med [95% CI]</th>
      <th scope="col">Med Wall</th>
      <th scope="col">Max Commit</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><code>S2.1</code> &lambda;/4 <code>CLT</code> (<code>cavity_qep</code>)</td>
      <td><code>30/30</code></td>
      <td><code>4.27%</code></td>
      <td><code>4.30% [3.49, 4.57]%</code></td>
      <td><code>5.37%</code></td>
      <td><code>69.46%</code></td>
      <td><code>69.59% [68.5, 69.9]%</code></td>
      <td><code>18.7 s</code></td>
      <td><code>5.27 GiB</code></td>
    </tr>
    <tr>
      <td><code>S2.1</code> &lambda;/4 <code>CLT</code> (<code>qep_and_driven</code>)*</td>
      <td><code>10/10</code></td>
      <td><code>13.70%</code>*</td>
      <td><code>13.56% [6.24, 14.38]%</code></td>
      <td><code>14.91%</code></td>
      <td><code>100.00%</code></td>
      <td><code>100.00% [84.1, 100.0]%</code></td>
      <td><code>165.4 s</code></td>
      <td><code>17.82 GiB</code></td>
    </tr>
    <tr>
      <td><code>S2.2</code> &lambda;/2 <code>NCap</code> (<code>cavity_qep</code>)</td>
      <td><code>20/20</code></td>
      <td><code>2.55%</code></td>
      <td><code>2.59% [2.39, 2.86]%</code></td>
      <td><code>4.82%</code></td>
      <td><code>439.00%</code></td>
      <td><code>435.75% [377.4, 494.2]%</code></td>
      <td><code>18.9 s</code></td>
      <td><code>19.71 GiB</code></td>
    </tr>
    <tr>
      <td><code>S2.2</code> &lambda;/2 <code>NCap</code> (<code>hybrid</code> diag.)</td>
      <td><code>20/20</code></td>
      <td><code>4.33%</code></td>
      <td><code>4.33% [4.10, 5.04]%</code></td>
      <td><code>7.28%</code></td>
      <td><strong><code>42.36%</code></strong></td>
      <td><strong><code>41.59% [31.5, 47.9]%</code></strong></td>
      <td><code>49.4 s</code></td>
      <td><code>17.87 GiB</code></td>
    </tr>
  </tbody>
</table>
</div>

*On `S2.1` (`12`-slab `r0105` and `r1192`), internal `cavity_qep` vs. driven Taubin $S\_{21}$ matched to `Delta f_r = 0.0000%` (`7.529310861` vs `7.529310861 GHz`) and `Delta kappa = 0.0042%–0.0061%`; on the remaining `8–9`-slab `qep_and_driven` runs, coarse vertical `dz` (enforced on `9480093a` to keep complex LU `< 18 GiB`) under-resolved CPW coupling (`*`). Meanwhile, `S3.4` 3D CPW airbridges (`Hole` landing posts + elevated `Op::Sheet` bridge decks at `z = 3 µm`) shifted the CPW resonance strictly monotonically downwards from `5.322455 GHz` (`N_b = 0`) through `5.237984 GHz` (`N_b = 4`) and `5.226573 GHz` (`N_b = 8`) to `5.207873 GHz` (`N_b = 16`, `-114.58 MHz` = `-7.16 MHz/bridge`).*

### 3.2 Cryogenic Hardware (`WM1`, `MUNINN`, `Dissipator`) &amp; 4-Way `QubitCavity` Equivalence

<div class="table-wrap" tabindex="0">
<table class="data-table" aria-label="WM1 6-qubit cryogenic hardware comparison">
  <thead>
    <tr>
      <th scope="col"><code>S4.1 WM1</code> Variant / Reference</th>
      <th scope="col"><code>f<sub>r</sub></code> RMSRE</th>
      <th scope="col"><code>f<sub>01</sub></code> RMSRE</th>
      <th scope="col"><code>&alpha;</code> RMSRE</th>
      <th scope="col"><code>g</code> RMSRE</th>
      <th scope="col"><code>&chi;</code> RMSRE</th>
      <th scope="col">Physical Mechanism</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><strong>SQuADDS Ansys HFSS (Published)</strong></td>
      <td><code>3.0%</code></td>
      <td>&mdash;</td>
      <td><code>4.1%</code></td>
      <td><code>10.4%</code></td>
      <td>&mdash;</td>
      <td>Adaptive mixed-order HFSS + Q3D reference (<code>&kappa; = 16.9%</code>)</td>
    </tr>
    <tr>
      <td><code>nyx W0</code> (Unbiased Nominal PEC)</td>
      <td><code>52.21%</code>*</td>
      <td><code>24.65%</code></td>
      <td><code>40.41%</code></td>
      <td><code>69.92%</code></td>
      <td><code>76.88%</code></td>
      <td>*<code>Q1,Q3,Q5,Q6 = 0.97–1.52%</code>; <code>Q2,Q4</code> hit spurious mode without <code>+0.9 µm</code> mask bias</td>
    </tr>
    <tr>
      <td><strong><code>nyx W1</code> (Etch-Biased PEC)</strong></td>
      <td><strong><code>1.32%</code></strong></td>
      <td><code>13.54%</code></td>
      <td><code>27.32%</code></td>
      <td><code>50.35%</code></td>
      <td><code>63.04%</code></td>
      <td><code>Q1..Q6</code>: <code>-1.52%, -0.98%, +1.43%, -1.69%, +0.97%, +1.15%</code> (unrefined JJ hurts <code>&alpha;/g</code>)</td>
    </tr>
    <tr>
      <td><code>nyx W2</code> (<code>W1</code> + Direct Lossless BCS)</td>
      <td><code>9.83%</code></td>
      <td><code>13.55%</code></td>
      <td><code>27.35%</code></td>
      <td><code>53.18%</code></td>
      <td><code>51.93%</code></td>
      <td>Direct <code>ibc_tris</code> frees <code>E_||</code> on coarse <code>~135 µm</code> P1 CPW edges (<code>-9.6%</code> shift; fixed by <code>FR-30</code>)</td>
    </tr>
    <tr>
      <td><code>nyx W3</code> (<code>W2</code> + 6 Bridges + Trench)</td>
      <td><code>11.42%</code></td>
      <td><code>13.72%</code></td>
      <td><code>27.67%</code></td>
      <td><code>53.52%</code></td>
      <td><code>49.27%</code></td>
      <td>6 airbridges + <code>100 nm</code> trench pull <code>f_r</code> by <code>-102..-123 MHz</code> (<code>-1.7%</code>) across <code>Q1..Q6</code></td>
    </tr>
  </tbody>
</table>
</div>

- **`S4.2 MUNINN` (`4/4` ok):** Reproduces exact experimental coherence ranking **`Ancilla (12.82 ms) > Qubit (11.22 ms) > Env (8.19 ms)`** (`32 > 31 > 28 µs` cryo experiment) and solves the coupled 3-qubit `1,085,076`-tet (`1.402M` Nédélec DOF) full chip in **`82.55 s` (`17.51 GiB`)**, extracting the 21-pair `ZZ` matrix (`max |ZZ| = 747.8 Hz`). On raw ungraded P1 elements (`9480093a`), smoothing the $r^{-1/2}$ rim field divergence under-concentrated `p_interface` by `~350×`—the exact reason `FR-32` (`ADR 0127`) added hybrid P2 electrostatic modal TLS.
- **`S4.3 Dissipator` (`2/2` ok):** `464,520`-tet 4-mode `craig_bampton` (`46.56 s`, `8.30 GiB`) extracts `f_r = 5.300 GHz` (`5.26%` vs `5.594 GHz`), `g_cd = 83.4 MHz`, `g_df = 115.4 MHz`, `g_qd = 88.8 kHz`, and runs a **100-point `squid_flux_sweep`** (`675`-dim Hilbert space) in **`1.10 s`** (`11 ms/pt`), resolving the `2g = 166.8 MHz` avoided crossing; the 4-port driven filter (`241,560` tets, `113.17 s`, `12.81 GiB`) gives `f_f = 10.60 GHz` vs `8.60 GHz` (`23.3%`) and `kappa_f = 150.6 MHz` vs `120.0 MHz` (`25.5%`).
- **`S2.3 + S3.2 QubitCavity` 4-Way Equivalence (`12/12` ok):** On identical meshes (`149.8k–221.8k` tets), closed `craig_bampton` (`M1`), passive-port QEP (`M2`), and 3-port `ems::driven` Schur BBQ + exact two-pole Kubo (`M3`) agree to `med |Delta f_01| = 1.38e-6%` (`M2`) and `5.0e-6%` (`M3`, `<= 0.0001%` on `11/12`; `1/12` coarse `z_slabs=8` CLT outlier), `med |Delta alpha| = 2.65e-6%` (`M2`, max `1.918%`) and `0.0056%` (`M3`, max `0.0941%`), with the Kubo Thomas–Reiche–Kuhn oscillator-strength sum rule satisfied to **`1.000000000000 ± 2.7e-10`** across all `12/12` designs.

## 4. Richardson GCI, Thread Determinism &amp; Candid Audit

{{ <plate src="figures/bench_squadds_gci_det_audit.png" number="PLATE B3" alt="Three-panel chart showing multi-level Richardson GCI convergence across six SQuADDS archetypes, NYX_THREADS 1 vs 8 determinism drift and speedup, and the baseline-to-v0.2.0 bug/feature audit matrix" caption="Numerical convergence and determinism: (a) S1.2 achieves exact p_obs = 2.00 while S1.4 on 9480093a jumps erratically from 43.08 -> 7.92 -> 42.58 fF as 300 nm fillet chords lock/unlock Ruppert Steiner insertion; (b) dfs AMG is bitwise identical (0.000e0 at 3.08–3.67x speedup), whereas 9480093a ems faer factorisation drifted 3.59e-10..1.15e-7 until FR-29; (c) live v0.2.0 verification status matrix." meta="Richardson GCI · NYX_THREADS=1 vs 8 · 9480093a -> v0.2.0 Audit" /> }}

### What We Audited as Wrong, Misleading, or Still Unverified

Pointing out where our own benchmarks or write-ups cut corners is more useful than polishing headline averages:

1. **Stale `9480093a` bug claims on `v0.2.0` vs. un-executed 418-run fleet re-sweep:** Before this update, the website presented Core Bugs `1–5` as unfixed limits even though `FR-25..FR-33` (`ADRs 0125–0127`) merged into `v0.2.0` and all five regression tests (`bug1`–`bug5`), `bug-checks` (`3/3`), and `fr25_33_e2e` (`3/3`) now pass. Equally, the **full 418-run SQuADDS fleet** (`S1`, `S2`, `Ref.0`, `WM1`, `MUNINN`) has **not** yet been re-run end-to-end on `v0.2.0`—so claiming Gate `G1`/`G2`/`G3` flipped across the whole 418-run suite would be premature until that sweep is re-executed.
2. **Misattributed `FR-11` reason in `docs/SQUADDS_BENCHMARK_REPORT.md` §4.1:** The original report stated that Core Bug 1 forced `S1.1–S1.4` to run zero-thickness (`200 nm` thickness suppressed). Inspecting `crates/nyx-engine/examples/squadds_bench/electro.rs:606` (`let need_fr11 = !is_thick_conformal && !is_planar_bem && !use_qp && t_metal > 0.0;`) reveals that **`FR-11` is intentionally skipped whenever `quarter_point` (`use_qp`) is enabled** because collapsed quarter-point Jacobians (`det J &rarr; 0`) cannot be paired safely with zero-thickness perimeter $I\_{\text{edge}}$ extraction. Thus `S1.1–S1.4` `qp_graded` remains zero-thickness even after `FR-25` fixed Bug 1 (explaining `S1.1`'s `-0.82%` negative bias against 200 nm Q3D).
3. **Headline tiles masked Gate `G1`/`G2`/`G3` failures:** Highlighting `1.11%` (`S1.1–S1.3`) obscured `S1.4` volumetric locking (`365.63%`, `HT weight = 414.8` pushing combined `S1.1–S1.4` HT median to `322.66%`), `Ref.0 QCap` (`104.59%`, `3/32` `oom_refused`), `Suite 2` (`f_r = 2.59%`, `kappa = 435.75%` under the unrefined `30 µm` port box vs `41.59%` hybrid), `WM1 W1` `alpha = 27.32%` / `g = 50.35%`, `WM1 W2` `f_r = 9.83%`, `S4.3 Dissipator` filter (`23.3% f_f` / `25.5% kappa_f`), and `MUNINN`'s `~350×` P1 edge-singularity `p_interface` underestimate (`8.2–12.8 ms` vs `28–32 µs`).
4. **Gate threshold mismatch between prose report and `gate.rs`:** `docs/SQUADDS_BENCHMARK_REPORT.md` §3 listed `G2` `S1` mutual `<= 2.20%` and `G1` `QubitCavity` `(f_r <= 0.15%, chi <= 6.0%)`, whereas `crates/nyx-engine/examples/squadds_bench/gate.rs` lines `738` and `795` enforce stricter ceilings (`S1` mutual `<= 1.20%`, `p95 <= 3.80%`, `MAE <= 0.40 fF`; `QubitCavity` `f_r <= 0.10%`, `chi <= 4.00%`).
5. **`squadds_0554_ec` CI target is algebraic reduction, not a 3D FEM field solve:** In `validation_cqed_cross_code.rs:518–555`, `squadds_0554_ec` (`0.0006%`) reads a frozen `3×3` Q3D Maxwell matrix from JSON and verifies `capacitance_matrix_with_params`'s Eq. (17) reduction to $E\_C$. The live 3D FEM capacitance validation in that test (`0.267% E_C`, `0.456% C_AB`) is an internal cross-code comparison (`volumetric_fem` + Prager–Synge vs. `planar_bem`), not an automated Q3D/QCap CI solve.
6. **Live `v0.2.0` `C0.1` narrow-gap `s = 2 µm` behaviour:** While `FR-11 calibrated` (`0.121% <= 0.30%`) passes Gate `G0` across all six gaps `s in {2, 4, 6, 10, 14, 20} µm`, `FR-11 default` reaches `0.559%` at `s = 2 µm` (`0.315%` at `4 µm`) and `AF-6 conformal` reaches `0.812%` at `s = 2 µm` (`0.402%` at `4 µm`)—higher than the `0.278%` / `0.295%` quoted on `s in {4, 6, 10, 20} µm` in the original report.
7. **`C0.2 Mode G2` and `planar_bem` finite-die outer capacitance bias:** Live `C0.2` shows two-box `1/R` extrapolation (`0.6L, 1.2L`) overshooting `ground_to_ground` (`C_gg`) by `10.33%` (and causing `2/84` Ablation `offdiag_pos = 3.75e-3` M-matrix violations), whereas single-box `AF-3 far_field(l=2)` hits `0.271%` on `C_gg` and `0.016%` on `C_xx` in half the wall time (`26.1 s` vs `56.0 s`). Likewise, `planar_bem` assumes an infinite stratified wafer and inflates finite-die `ground_to_ground` by `+86%..+112%`.

## 5. Live `v0.2.0` Verification Output

Executed directly on `nyx v0.2.0` (`--release --test-threads=1`):

{% <solver_log cmd="cargo test --release -p nyx-engine --test squadds_engine_smoke -- --test-threads=1"> %}
squadds_smoke (nyx-analysis): 4 passed; 0 failed (30.24 s)
  bug1_fr11_metal_thickness_on_finite_die_fails ......................... ok
  dissipator_dc_squid_craig_bampton_vs_rom_port_flux_sweep_smoke ........ ok
  muninn_3d_tls_participation_nine_param_oxide_and_purcell_smoke ........ ok
  transmon_cross_3net_mode_g2_far_field_and_i_edge_thickness_smoke ...... ok

squadds_engine_smoke (nyx-engine): 8 passed; 0 failed (74.62 s)
  airbridge_hole_post_and_deck_sheet_facet_preservation_smoke ........... ok
  bug2_cavity_refined_lumped_port_stalls ................................ ok
  bug3_sheet3d_z_coarsen_cap_collapse_and_distortion .................... ok
  bug4_sheet3d_narrow_gap_steiner_locking ............................... ok
  bug5_ems_thread_determinism_drift ..................................... ok
  clt_quarter_wave_qep_vs_driven_taubin_fit_smoke ....................... ok
  nyx_threads_1_vs_8_determinism_smoke .................................. ok
  unified_qubit_cavity_m1_m2_m3_equivalence_smoke ....................... ok

fr25_33_e2e (nyx-engine): 3 passed; 0 failed (1.93 s)
  fr30_perturbative_bcs_ibc_cavity_through_engine_call .................. ok
  fr32_hybrid_quasi_electrostatic_modal_tls_through_engine_call ......... ok
  fr33_driven_blr_ams_fgmres_and_backend_memory_calibration ............. ok

validation_cqed_cross_code (nyx-engine): 3 passed; 0 failed (45.60 s)
  cavity_te101_freq:  S=6.246127e9 Hz  D=6.245676e9 Hz  E=+0.0072%  ok
  cavity_te101_q0:    S=1.052194e4     D=1.080604e4     E=-2.6291%  ok
  coax_c_exact:       S=5.907764e-14 F D=5.924750e-14 F E=-0.2867%  ok
  pocket_ec_bem_fem:  S=1.003357e9 Hz  D=1.006045e9 Hz  E=-0.2672%  ok
  pocket_cab_bem_fem: S=7.727211e-15 F D=7.692129e-15 F E=+0.4561%  ok
  squadds_0554_ec:    S=1.103047e8 Hz  D=1.103053e8 Hz  E=-0.0006%  ok

squadds_bench bug-checks (v0.2.0): 3/3 ok (0 failed / reproduced)
  bug1_tls_fr11_finite_die: status=ok (0.21 s, 52 perimeter segments)
  bug2_cavity_refined_lumped_port: status=ok (0.87 s, 0 spurious modes < 1 GHz)
  bug3_sheet3d_z_coarsen: status=ok (1.42 s, 130,548 -> 70,004 cells, delta=0.738%)
{% </solver_log> %}
