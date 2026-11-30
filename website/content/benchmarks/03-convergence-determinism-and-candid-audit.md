+++
title = "Gate Scorecard, Convergence, Determinism & Candid Audit"
date = 2026-11-30
weight = 3
slug = "convergence-determinism-audit"
description = "Full Gate G0–G3 scorecard on 9480093a vs live CI status, 3-grid Richardson GCI behaviour, 1-vs-8 thread determinism, and seven candid findings where reports or solvers fell short."

[extra]
kicker = "BENCHMARK 03 · GATES, CONVERGENCE & CANDID AUDIT"
suite_tag = "Gates G0–G3 · Richardson GCI · NYX_THREADS 1 vs 8 · Audit"
baseline = "9480093a + v0.2+ live checks"
tags = "Gate G0–G3 · GCI · Thread Determinism · 7 Audit Findings"
math = true
+++

Trustworthy benchmarks show the failing gates alongside the passing headlines. This report gives the complete `Gate G0–G3` pass/fail ledger on the `9480093a` baseline (`410/418` runs completed, `98.1%`), compares it directly against live post-`FR-25..33` CI status, analyses mesh convergence and thread reproducibility, and documents seven places where either the solver or our own earlier documentation was misleading.

## 1. Gate `G0–G3` Scorecard (`9480093a` Baseline vs. Live CI Status)

Every check ran on unmodified commit `9480093a` with deterministic seed `SHA256("nyx-squadds-v2") = 4b4b6850...` and pinned upstream commits for `SQuADDS_DB`, `SQuADDS_PlanarCapacitance`, `WM1`, `MUNINN`, and `Dissipator`, inside a `19.71 GiB` peak Windows commit ceiling. Fixes `FR-25..FR-33` (`ADRs 0125–0127`) now pass their targeted CI tests; a fresh full 418-run fleet sweep is scheduled for the `v0.3` release pipeline.

<div class="table-wrap" role="region" aria-label="Gate G0 to G3 scorecard on 9480093a baseline vs live CI" tabindex="0">
<table class="data-table" aria-label="Gate G0 to G3 scorecard on 9480093a baseline vs live CI">
  <thead>
    <tr>
      <th scope="col">Gate</th>
      <th scope="col">Criterion</th>
      <th scope="col">Gate Threshold (<code>gate.rs</code>)</th>
      <th scope="col">Observed (<code>9480093a</code>)</th>
      <th scope="col"><code>9480093a</code></th>
      <th scope="col">Live CI Status</th>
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
      <td>Pending full P1 re-run on <code>v0.3</code></td>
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
      <td>Smoke <code>M1/M2/M3</code> &amp; <code>FR-33</code> BLR/AMS E2E pass</td>
    </tr>
    <tr>
      <td><code>G2</code></td>
      <td>Phase 2 Core completion (<code>100</code> S1 + <code>64</code> EM)</td>
      <td><code>&ge; 98%</code> (<code>gate.rs</code> checks <code>&ge; 99%</code>)</td>
      <td><code>164/164</code> (<code>100.0%</code>, zero crashes/timeouts)</td>
      <td><span class="status-badge status-badge--pass">PASS</span></td>
      <td>Pending full P2 re-run on <code>v0.3</code></td>
    </tr>
    <tr>
      <td><code>G2</code></td>
      <td>Suite 1 vs. Q3D HT-weighted Self / Mutual Med</td>
      <td>Self <code>&le; 0.90%</code>, Mut <code>&le; 1.20%</code>, <code>p95 &le; 3.80%</code>, MAE <code>&le; 0.40 fF</code></td>
      <td><code>S1.1&ndash;S1.4</code> HT: <code>322.66% / 633.31%</code> (<code>S1.1&ndash;S1.3</code> HT: <code>1.04% / 3.32%</code>; <code>S1.2/S1.3</code> <code>0.62%/0.58%</code>)</td>
      <td><span class="status-badge status-badge--fail">FAIL</span></td>
      <td><code>FR-28 bug4</code> Steiner lock passes in CI; S1.4 sweep pending</td>
    </tr>
    <tr>
      <td><code>G2</code></td>
      <td>Suite 2 vs. HFSS HT-weighted <code>f<sub>r</sub></code> / <code>&kappa;</code> (<code>n=60</code>)</td>
      <td><code>f<sub>r</sub> &le; 1.00%</code>, <code>&kappa; &le; 8.00%</code> (<code>p95 &le; 2.2% / 18%</code>)</td>
      <td><code>f<sub>r</sub></code> HT Med <code>2.59%</code>, <code>&kappa;</code> HT Med <code>435.75%</code> (<code>hybrid</code>: <code>41.59%</code>)</td>
      <td><span class="status-badge status-badge--fail">FAIL</span></td>
      <td><code>FR-26 bug2</code> port-refinement passes in CI; S2 sweep pending</td>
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

## 2. Richardson Convergence & Thread Determinism

{{ <plate src="figures/bench_squadds_gci_det_audit.png" number="PLATE B3" alt="Three-panel chart showing multi-level Richardson GCI convergence across six SQuADDS archetypes, NYX_THREADS 1 vs 8 determinism drift and speedup, and the baseline-to-v0.2.0 bug/feature audit matrix" caption="Numerical convergence and parallel reproducibility: (a) S1.2 achieves clean p_obs = 2.00 while S1.4 on 9480093a jumps erratically from 43.08 -> 7.92 -> 42.58 fF as 300 nm fillet chords lock/unlock Ruppert Steiner insertion; (b) dfs AMG is bitwise identical (0.000e0 at 3.08–3.67x speedup), whereas 9480093a ems faer factorisation drifted 3.59e-10..1.15e-7 until FR-29; (c) live CI bug/feature verification matrix." meta="Richardson GCI · NYX_THREADS=1 vs 8 · Baseline -> Current Audit" /> }}

- **Mesh convergence behaviour:** `S1.2 NCap` converges smoothly at second order ($p\_{\text{obs}} = 2.00$). By contrast, `S1.4 GenIDC` on `9480093a` oscillated (`43.08 -> 7.92 -> 42.58 fF`) across coarse, medium, and fine levels whenever tiny `300 nm` finger fillets toggled Ruppert Steiner limits—making `GCI` error estimation invalid until `FR-28` fixed cross-gap locking.
- **Bitwise thread determinism (`NYX_THREADS = 1` vs `8`):** `dfs` Algebraic Multigrid (`AMG`) achieved **`0.000e0`** relative difference across all `4/4` paired circuits while speeding up **`3.08×–3.67×`**. Conversely, `9480093a` `ems` sparse `LU` (`faer`) drifted **`3.59e-10` to `1.15e-7`** because parallel supernodal reductions re-ordered floating-point additions. `FR-29` (`ADR 0125`) switched assembly to fixed-chunk reduction trees and serial supernodal merges, cutting drift below **`1e-13`** in CI (`bug5_ems_thread_determinism_drift`).

## 3. Candid Engineering Audit: Seven Issues Found

Pointing out where our own solvers or earlier reports cut corners is more useful than polishing headline medians:

1. **Stale bug claims vs. un-run `418`-design fleet sweep:** Earlier website copy still described Core Bugs `1–5` as unfixed, even though `FR-25..FR-33` (`ADRs 0125–0127`) merged and all five bug regressions (`bug1–bug5`), `bug-checks` (`3/3`), and `fr25_33_e2e` (`3/3`) now pass in CI. Equally, the **full `418`-run SQuADDS fleet** (`S1`, `S2`, `Ref.0`, `WM1`, `MUNINN`) has **not** yet been re-run end-to-end after those fixes—so claiming Gate `G1–G3` flipped across the whole fleet would be premature before the `v0.3` re-run.
2. **Misattributed `FR-11` skip reason in `docs/SQUADDS_BENCHMARK_REPORT.md` §4.1:** The initial report blamed Core Bug 1 for forcing `S1.1–S1.4` to run zero-thickness (`200 nm` metal suppressed). Reading `crates/nyx-engine/examples/squadds_bench/electro.rs:606` (`let need_fr11 = !is_thick_conformal && !is_planar_bem && !use_qp && t_metal > 0.0;`) shows **`FR-11` is intentionally disabled whenever `quarter_point` (`use_qp`) is enabled** because collapsed quarter-point Jacobians ($\det J \to 0$) cannot pair safely with perimeter $I\_{\text{edge}}$ integrals. Thus `S1.1–S1.4` `qp_graded` remains zero-thickness even after `FR-25` fixed Bug 1 (explaining `S1.1`'s `-0.82%` signed bias against `200 nm` Q3D).
3. **Headline scorecard tiles hid Gate `G1`/`G2`/`G3` failures:** Quoting `1.11%` (`S1.1–S1.3`) hid `S1.4` volumetric locking (`365.63%`, weight `414.8` pushing combined `S1.1–S1.4` HT median to `322.66%`), `Ref.0 QCap` (`104.59%`, `3/32` `oom_refused`), `Suite 2` (`f_r = 2.59%`, `kappa = 435.75%` under the unrefined `30 µm` port box vs `41.59%` hybrid), `WM1 W1` `alpha = 27.32%` / `g = 50.35%`, `WM1 W2` `f_r = 9.83%`, `S4.3 Dissipator` filter (`23.3% f_f` / `25.5% kappa_f`), and `MUNINN`'s `~350×` `P1` edge-singularity `p_interface` underestimate (`8.2–12.8 ms` vs `28–32 µs`).
4. **Gate threshold mismatch between prose report and `gate.rs`:** `docs/SQUADDS_BENCHMARK_REPORT.md` §3 listed `G2` `S1` mutual `<= 2.20%` and `G1` `QubitCavity` (`f_r <= 0.15%`, `chi <= 6.0%`), whereas `crates/nyx-engine/examples/squadds_bench/gate.rs:738,795` enforces tighter ceilings (`S1` mutual `<= 1.20%`, `p95 <= 3.80%`, `MAE <= 0.40 fF`; `QubitCavity` `f_r <= 0.10%`, `chi <= 4.00%`).
5. **`squadds_0554_ec` in CI is an algebraic check, not a 3D FEM field solve:** In `validation_cqed_cross_code.rs:518–555`, `squadds_0554_ec` (`0.0006%`) reads a frozen `3×3` Q3D Maxwell matrix from JSON and verifies `capacitance_matrix_with_params`'s Eq. (17) reduction to $E\_C$. The live 3D FEM capacitance validation in that test (`0.267% E_C`, `0.456% C_AB`) compares `nyx` volumetric FEM against `nyx` `planar_bem`—an internal cross-code check, not an automated Ansys Q3D run.
6. **Live `C0.1` behaviour at `s = 2 µm`:** `FR-11 calibrated` (`0.121% <= 0.30%`) passes Gate `G0` across all six gaps `s in {2, 4, 6, 10, 14, 20} µm`. However, `FR-11 default` reaches `0.559%` at `s = 2 µm` (`0.315%` at `4 µm`) and `AF-6 conformal` reaches `0.812%` at `s = 2 µm` (`0.402%` at `4 µm`)—higher than the `0.278%` / `0.295%` quoted on `s in {4, 6, 10, 20} µm` in the original report.
7. **`Mode G2` and `planar_bem` outer capacitance bias:** Live `C0.2` shows two-box $1/R$ extrapolation (`0.6L, 1.2L`) overshooting `ground_to_ground` ($C\_{gg}$) by `10.33%` (and causing `2/84` Ablation `offdiag_pos = 3.75e-3` M-matrix violations). Single-box `AF-3 far_field(l=2)` hits **`0.271%`** on $C\_{gg}$ and **`0.016%`** on $C\_{xx}$ in half the wall time (`26.1 s` vs `56.0 s`). Likewise, `planar_bem` models an infinite layered wafer and inflates finite-die `ground_to_ground` by **`+86%..+112%`**.

{% <callout title="Opt-In GPU Execution Today (ADR 146)" kind="note"> %}
Default CPU runs in `nyx` are 100% pure Rust. Optional `--features gpu` compute kernels (`femcore::linalg::gpu`, `fdtd::gpu`, `dgtd_gpu`) run portable WGSL shaders via `wgpu` rather than Rust-on-GPU (`CubeCL` / `rust-gpu`).
{% </callout> %}
