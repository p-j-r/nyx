+++
title = "Electromagnetic Resonators, Airbridges & Cryogenic Hardware"
date = 2026-11-30
weight = 2
slug = "squadds-em-cryogenic-hardware"
description = "3D waveguide resonators vs Ansys HFSS, 3D airbridges, MIT-LL WM1 6-qubit measurements, MUNINN T1 coherence ordering, Dissipator SQUID sweeps, and 4-way QubitCavity equivalence."

[extra]
kicker = "BENCHMARK 02 · EM RESONATORS & CRYO HARDWARE"
suite_tag = "Suite 2 (60) · S3.4 (4) · WM1 (24) · MUNINN (4) · Dissipator (2) · QubitCavity (12)"
baseline = "9480093a + v0.2+ live C0.3"
tags = "S2.1/S2.2 vs HFSS · WM1 · MUNINN · Dissipator · Kubo TRK"
math = true
+++

Electromagnetic simulation of quantum chips must capture resonant frequency ($f\_r$), external coupling linewidth ($\kappa$), anharmonicity ($\alpha$), qubit–cavity coupling ($g$), dispersive shift ($\chi$), and millikelvin dielectric loss ($T\_1$). This report covers `60` SQuADDS resonator designs against Ansys High Frequency Structure Simulator (`HFSS`), `3D` airbridge tuning (`S3.4`), three published cryogenic experiments (`WM1`, `MUNINN`, `Dissipator`), and `12` coupled `QubitCavity` cross-checks.

Every core `9480093a` EM run finished cleanly without crashes (`88/88` core EM and `30/30` core hardware, peaking at `19.71 GiB` commit). With an etch-biased Perfect Electric Conductor (`PEC`) model (`W1`), `nyx` matches `WM1` readout frequencies to **`1.32%`** root-mean-square relative error (`RMSRE`)—**`2.3×`** closer to lab hardware than the published `3.0%` `HFSS` reference. At the same time, unrefined port exclusion boxes hurt baseline linewidth (`kappa`) and nonlinear couplings ($\alpha, g, \chi$), driving fixes `FR-26`, `FR-30`, `FR-32`, and `FR-33` now verified in CI.

{{ <plate src="figures/bench_squadds_em_hardware.png" number="PLATE B2" alt="Four-panel electromagnetic and cryogenic hardware benchmark plate covering Suite 2 resonators vs HFSS, S4.1 WM1 6-qubit readout parity, S3.4 airbridge shift and MUNINN coherence ranking, and 4-way QubitCavity equivalence" caption="Electromagnetic and cryogenic hardware benchmarks on 9480093a plus live C0.3: (a) unrefined port boxes inflate S2.2 NCap kappa to 439%, while hybrid electrostatic C_c cuts kappa 10.4x to 42.4%; (b) WM1 W1 etch-biased PEC matches cryo measurements to 1.32% RMSRE vs 3.0% HFSS; (c) S3.4 airbridges shift f_r by -7.16 MHz/bridge and MUNINN matches experimental T_1 ordering; (d) 4-way QubitCavity equivalence satisfies the Kubo TRK sum rule to 1.000000000000 ± 2.7e-10." meta="Suite 2 · S3.4 · S4.1 WM1 · S4.2 MUNINN · S2.3+S3.2 QubitCavity" /> }}

## 1. Suite 2 Resonators (`S2.1`, `S2.2`), `C0.3` & 3D Airbridges (`S3.4`)

On the `9480093a` baseline, `Core Bug 2` stalled the `krylov_schur` eigensolver whenever mesh refinement touched a `rank1` lumped port or Josephson junction (`JJ`) sheet. To prevent stalls, every `9480093a` chip locked an unrefined `30 µm` box around `port_in`, `port_out`, and `jj_sheet` (`163/163` workaround). Leaving `P1` port tetrahedra that coarse inflated port capacitance and external linewidth $\kappa$ in Suite 2.

<div class="table-wrap" role="region" aria-label="Suite 2 resonator benchmarks against Ansys HFSS" tabindex="0">
<table class="data-table data-table--compact" aria-label="Suite 2 resonator benchmarks against Ansys HFSS">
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
      <td class="tabular"><code>30/30</code></td>
      <td class="tabular"><code>4.27%</code></td>
      <td class="tabular"><code>4.30% [3.49, 4.57]%</code></td>
      <td class="tabular"><code>5.37%</code></td>
      <td class="tabular"><code>69.46%</code></td>
      <td class="tabular"><code>69.59% [68.5, 69.9]%</code></td>
      <td class="tabular"><code>18.7 s</code></td>
      <td class="tabular"><code>5.27 GiB</code></td>
    </tr>
    <tr>
      <td><code>S2.1</code> &lambda;/4 <code>CLT</code> (<code>qep_and_driven</code>)*</td>
      <td class="tabular"><code>10/10</code></td>
      <td class="tabular"><code>13.70%</code>*</td>
      <td class="tabular"><code>13.56% [6.24, 14.38]%</code></td>
      <td class="tabular"><code>14.91%</code></td>
      <td class="tabular"><code>100.00%</code></td>
      <td class="tabular"><code>100.00% [84.1, 100.0]%</code></td>
      <td class="tabular"><code>165.4 s</code></td>
      <td class="tabular"><code>17.82 GiB</code></td>
    </tr>
    <tr>
      <td><code>S2.2</code> &lambda;/2 <code>NCap</code> (<code>cavity_qep</code>)</td>
      <td class="tabular"><code>20/20</code></td>
      <td class="tabular"><code>2.55%</code></td>
      <td class="tabular"><code>2.59% [2.39, 2.86]%</code></td>
      <td class="tabular"><code>4.82%</code></td>
      <td class="tabular"><code>439.00%</code></td>
      <td class="tabular"><code>435.75% [377.4, 494.2]%</code></td>
      <td class="tabular"><code>18.9 s</code></td>
      <td class="tabular"><code>19.71 GiB</code></td>
    </tr>
    <tr>
      <td><code>S2.2</code> &lambda;/2 <code>NCap</code> (<code>hybrid</code> diag.)</td>
      <td class="tabular"><code>20/20</code></td>
      <td class="tabular"><code>4.33%</code></td>
      <td class="tabular"><code>4.33% [4.10, 5.04]%</code></td>
      <td class="tabular"><code>7.28%</code></td>
      <td class="tabular"><strong><code>42.36%</code></strong></td>
      <td class="tabular"><strong><code>41.59% [31.5, 47.9]%</code></strong></td>
      <td class="tabular"><code>49.4 s</code></td>
      <td class="tabular"><code>17.87 GiB</code></td>
    </tr>
  </tbody>
</table>
</div>

### Internal Method Self-Consistency (`C0.3`) & 3D Airbridge Shift (`S3.4`)

- **QEP vs. driven $S\_{21}$ Taubin fit match on identical meshes:** In `S2.1` (`12`-slab `r0105` and `r1192`), `cavity_qep` and driven Taubin $S\_{21}$ matched to `Delta f_r = 0.0000%` (`7.529310861 GHz`) and `Delta kappa = 0.0042%–0.0061%`. On live `C0.3` (`45.6k`-tet CLT hanger), QEP (`8.312144 GHz`, `2.182 MHz`, `2.84 s`) and driven Taubin (`8.312143 GHz`, `2.179 MHz`, `6.25 s`) agree to **`0.000010%`** in $f\_r$ and **`0.133%`** in $\kappa$ (`PASS`). On the remaining `8–9`-slab `qep_and_driven` runs (`*`), coarse vertical `dz` (used on `9480093a` to keep complex LU under `18 GiB`) under-resolved CPW coupling.
- **`S3.4` 3D CPW Airbridges (`4/4` ok):** Modelling real `Hole` landing posts and elevated `Op::Sheet` bridge decks at `z = 3 µm` pulled the CPW frequency down strictly monotonically from `5.322455 GHz` (`N_b = 0`) through `5.237984 GHz` (`4`) and `5.226573 GHz` (`8`) to `5.207873 GHz` (`16`), giving a clean **`-114.58 MHz`** total shift (**`-7.16 MHz/bridge`**).

## 2. Cryogenic Hardware Benchmarks (`WM1`, `MUNINN`, `Dissipator`)

Real cryogenic chips add lithography bias, kinetic inductance from superconducting aluminium/niobium, airbridges, silicon trenches, and surface-oxide dielectric loss.

<div class="table-wrap" role="region" aria-label="WM1 6-qubit cryogenic hardware comparison" tabindex="0">
<table class="data-table data-table--compact" aria-label="WM1 6-qubit cryogenic hardware comparison">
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
      <td class="tabular"><code>3.0%</code></td>
      <td class="tabular">&mdash;</td>
      <td class="tabular"><code>4.1%</code></td>
      <td class="tabular"><code>10.4%</code></td>
      <td class="tabular">&mdash;</td>
      <td>Adaptive mixed-order HFSS + Q3D reference (<code>&kappa; = 16.9%</code>)</td>
    </tr>
    <tr>
      <td><code>nyx W0</code> (Unbiased Nominal PEC)</td>
      <td class="tabular"><code>52.21%</code>*</td>
      <td class="tabular"><code>24.65%</code></td>
      <td class="tabular"><code>40.41%</code></td>
      <td class="tabular"><code>69.92%</code></td>
      <td class="tabular"><code>76.88%</code></td>
      <td>*<code>Q1,Q3,Q5,Q6 = 0.97–1.52%</code>; <code>Q2,Q4</code> hit spurious mode without <code>+0.9 µm</code> mask bias</td>
    </tr>
    <tr>
      <td><strong><code>nyx W1</code> (Etch-Biased PEC)</strong></td>
      <td class="tabular"><strong><code>1.32%</code></strong></td>
      <td class="tabular"><code>13.54%</code></td>
      <td class="tabular"><code>27.32%</code></td>
      <td class="tabular"><code>50.35%</code></td>
      <td class="tabular"><code>63.04%</code></td>
      <td><code>Q1..Q6</code>: <code>-1.52%, -0.98%, +1.43%, -1.69%, +0.97%, +1.15%</code> (unrefined JJ box hurts <code>&alpha;/g</code>)</td>
    </tr>
    <tr>
      <td><code>nyx W2</code> (<code>W1</code> + Direct Lossless BCS)</td>
      <td class="tabular"><code>9.83%</code></td>
      <td class="tabular"><code>13.55%</code></td>
      <td class="tabular"><code>27.35%</code></td>
      <td class="tabular"><code>53.18%</code></td>
      <td class="tabular"><code>51.93%</code></td>
      <td>Direct <code>ibc_tris</code> frees <code>E<sub>||</sub></code> on coarse <code>~135 µm</code> P1 CPW edges (<code>-9.6%</code> shift; fixed by <code>FR-30</code>)</td>
    </tr>
    <tr>
      <td><code>nyx W3</code> (<code>W2</code> + 6 Bridges + Trench)</td>
      <td class="tabular"><code>11.42%</code></td>
      <td class="tabular"><code>13.72%</code></td>
      <td class="tabular"><code>27.67%</code></td>
      <td class="tabular"><code>53.52%</code></td>
      <td class="tabular"><code>49.27%</code></td>
      <td>6 airbridges + <code>100 nm</code> trench pull <code>f<sub>r</sub></code> by <code>-102..-123 MHz</code> (<code>-1.7%</code>) across <code>Q1..Q6</code></td>
    </tr>
  </tbody>
</table>
</div>

- **`S4.2 MUNINN` (`4/4` ok):** Reproduces the experimental coherence ranking **`Ancilla (12.82 ms) > Qubit (11.22 ms) > Env (8.19 ms)`** (lab measurements: `32 > 31 > 28 µs`). The full 3-qubit coupled chip (`1,085,076` tetrahedra, `1.402M` Nédélec DOFs) solves in **`82.55 s`** (`17.51 GiB`) and extracts the 21-pair `ZZ` crosstalk matrix (`max |ZZ| = 747.8 Hz`). Because raw ungraded `P1` Nédélec elements smooth the $r^{-1/2}$ metal-edge singularity, baseline `9480093a` underestimated `p_interface` by `~350×`—the direct motivation for `FR-32` (`ADR 0127`), which couples full-chip `ems::cavity` Reduced-Order Models (`ROM`) with fine `P2` `dfs::electrostatic` edge fields.
- **`S4.3 Dissipator` (`2/2` ok):** A `464,520`-tet 4-mode `craig_bampton` solve (`46.56 s`, `8.30 GiB`) extracts `f_r = 5.300 GHz` (`5.26%` vs `5.594 GHz`), `g_cd = 83.4 MHz`, `g_df = 115.4 MHz`, and `g_qd = 88.8 kHz`. A **100-point `squid_flux_sweep`** (`675`-dim Hilbert space) runs in **`1.10 s`** (`11 ms/point`) and resolves the `2g = 166.8 MHz` avoided crossing. The 4-port driven filter (`241,560` tets, `113.17 s`, `12.81 GiB`) yields `f_f = 10.60 GHz` vs `8.60 GHz` (`23.3%`) and `kappa_f = 150.6 MHz` vs `120.0 MHz` (`25.5%`).

## 3. Four-Way `QubitCavity` Equivalence & Kubo TRK Sum Rule (`12/12`)

On identical 3D meshes (`149.8k–221.8k` tetrahedra) across `12` stratified `QubitCavity` circuits, three independent quantisation pipelines agree closely:

1. **Method M1 (`craig_bampton`):** Closed port-reduced `Craig–Bampton` circuit quantisation.
2. **Method M2 (Passive-Port `QEP`):** Quadratic Eigenvalue Problem with linearised junction admittance.
3. **Method M3 (3-Port `ems::driven` Schur `BBQ` + Exact Two-Pole `Kubo`):** Driven port impedance matrix reduced via Schur complement and exact Thomas–Reiche–Kuhn (`TRK`) oscillator decomposition.

Across all `12/12` circuits:
- Median $|\Delta f\_{01}| = 1.38\times 10^{-6}\%$ (`M2`) and `5.0e-6%` (`M3`, $\le 0.0001\%$ on `11/12` designs; `1/12` coarse `z_slabs=8` CLT outlier).
- Median $|\Delta\alpha| = 2.65\times 10^{-6}\%$ (`M2`, max `1.918%`) and `0.0056%` (`M3`, max `0.0941%`).
- Every run satisfies the **Kubo TRK sum rule** to **`1.000000000000 ± 2.7e-10`**.
