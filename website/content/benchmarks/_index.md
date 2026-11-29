+++
title = "ASME V&V 20 Benchmarks"
description = "Verification, validation, SQuADDS superconducting circuit benchmarks, Roache GCI convergence, and candid disclosures of current solver and GPU limits."
template = "benchmarks.html"
+++

Validation in `nyx` lives inside repeatable integration tests (`crates/nyx-engine/tests/validation_*.rs`) backed by versioned JSON targets under `benchmarks/validation/*.json`. Reporting both passing regimes and unresolved bottlenecks keeps the numbers useful for real design decisions.

## ASME V&V 20 Explicit `AND` Rule

Every validation target pairs an experimental or cross-code reference value $D$, input parameter uncertainty $u\_{\text{input}}$, reference uncertainty $u\_D$, tolerance ceiling $\mathrm{tol} = \mathrm{tol}\_{\mathrm{rel}} |D| + \mathrm{tol}\_{\mathrm{abs}}$, and coverage factor $k$ (typically $k = 2.0$). Numerical discretisation uncertainty $u\_{\text{num}}$ comes directly from two- or three-grid Roache Grid Convergence Index refinement. A suite passes only when both criteria hold together:

$$|S - D| \le \mathrm{tol}\_{\mathrm{rel}} |D| + \mathrm{tol}\_{\mathrm{abs}} \qquad \text{AND} \qquad |S - D| \le k \sqrt{u\_{\text{num}}^2 + u\_{\text{input}}^2 + u\_D^2}$$

Where `nyx` supplies deterministic Prager–Synge complementary capacitance brackets $[S\_{\text{low}}, S\_{\text{up}}]$, the epistemic half-width $\delta\_{\text{ep}} = \frac{1}{2}(S\_{\text{up}} - S\_{\text{low}})$ is never folded into Gaussian variance; instead the test checks $|S\_{\text{mid}} - D| \le \delta\_{\text{ep}} + k \sqrt{u\_{\text{input}}^2 + u\_D^2}$.

## SQuADDS cQED Comprehensive Benchmark (418 Runs)

An unmodified baseline was evaluated across 418 runs against Ansys Q3D, Ansys HFSS, FasterCap, and three fabricated cryogenic multi-qubit chips (WM1, MUNINN, and Dissipator), completing 410 of 418 runs overall (98.1%) and 100.0% across Phase 0 Smoke (32/32), Phase 1 Cryogenic Hardware (30/30), and Phase 2 Core (164/164) within a 19.71 GiB peak memory ceiling:

- **Planar cQED electrostatics (`S1.1–S1.3`, 60/60 ok):** `dfs::electro` (`order = 2`, quarter-point edge grading plus spherical-harmonic far field) reaches 1.11% unweighted (1.04% Horvitz–Thompson) median self-capacitance error against Ansys Q3D (0.67% on NCap, 0.59% on CapNInterdigitalTee, 1.53% on TransmonCross), with 1.369 fF mean absolute error, −0.06% signed bias, and bitwise-exact (`0.000e0`) multi-threaded AMG determinism at 3.08×–3.67× speedup on 8 threads.
- **Certified Prager–Synge bounds & 3-layer planar BEM:** Equilibrated H(div) `flux_bounds` brackets 68 of 69 Q3D matrix entries (98.6%) across `S1.1–S1.4`. On narrow-gap `S1.4` geometries, `planar_bem` solves stratified wafers 76× faster (1.03 s) at 4.04% self-capacitance median error.
- **Cryogenic hardware (WM1, MUNINN, Dissipator):** With mask-verified +0.9 µm lithographic etch bias, `ems::cavity` PEC (`WM1 W1`) predicts all six readout resonators to 1.32% RMSRE (compared with 3.0% for the published HFSS reference). MUNINN reproduces the measured coherence ordering (Ancilla 12.82 ms > Qubit 11.22 ms > Env 8.19 ms) and solves the 1,085,076-tet (1.402M-DOF) 3-qubit chip in 82.55 s. Dissipator executes a 100-point DC-SQUID flux sweep (675-dim Craig–Bampton Hilbert space) in 1.10 s.
- **4-way `QubitCavity` equivalence (12/12 ok):** Closed Craig–Bampton (`M1`), passive-port QEP (`M2`), and 3-port driven Schur BBQ + two-pole Kubo (`M3`) agree to 1.38e-6% median frequency difference (`M2`) and 5.0e-6% (`M3`), with Thomas–Reiche–Kuhn oscillator-strength sum rules satisfied to $1.000000000000 \pm 2.7\times 10^{-10}$.

## Honest Disclosures: Known Limitations

1. **Opt-in GPU kernels use `wgpu` / WGSL today (ADR 146):** Default builds execute strictly in Rust on CPU with zero GPU dependencies. Enabling `--features gpu` activates cross-vendor `wgpu` compute kernels (`femcore::linalg::gpu`, `fdtd::gpu`, `dgtd_gpu`) whose shaders are currently authored in WGSL rather than Rust on the GPU; long-term, the backend-agnostic `Vector` trait layer is designed to migrate to Rust-native GPU toolchains (`CubeCL` or `rust-gpu`) once portable `f64` support matures.
2. **Finite-die `FR-11` thickness guard:** `crates/nyx-analysis/src/tls.rs` can misclassify vertical `Si|Vac` outer die sidewalls as etched trenches when `sub_box` sits inside a larger vacuum box, blocking `metal_thickness_m` edge corrections on finite-die stacks.
3. **Refined `rank1` port exclusion trade-off:** Refining `rank1` lumped port/JJ sheets places interior port vertices into `cond_vertices`, dropping zero-gradient columns and stalling `krylov_schur`. An unrefined 30 µm port-exclusion box prevents hangs (163/163 EM ok) at the cost of coarse P1 port capacitance (kappa HT median 435.75% vs 41.59% in hybrid mode).
4. **Multi-layer `z_coarsen` & narrow-gap Steiner locking:** Enabling `z_coarsen` in `sheet3d.rs` can collapse exterior boundary labels; dense 200–300 nm GDS fillets across 2–3 µm gaps exhaust `max_steiner_multiplier = 20` in Ruppert 2D refinement (365.6% volumetric error on `S1.4`, avoided cleanly by `planar_bem` at 4.04%).
5. **3D `ems` parallel `faer` thread drift:** Whereas `dfs` AMG is bitwise deterministic (`0.000e0`), 3D `ems` parallel `faer` direct factorisation exhibits 3.59e-10 to 1.15e-7 relative drift between 1 and 8 threads.
