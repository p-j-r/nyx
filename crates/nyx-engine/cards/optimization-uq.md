# Optimization, Adjoints & Uncertainty Quantification

Choose the right uncertainty, sensitivity, or reduced-order workflow for your physics goal.

## 1. Discrete Adjoints & Goal-Oriented AMR
- Finite-difference sweeps scale as O(N_params) solves and suffer cancellation noise; discrete adjoints (`sensitivity_run`, `optimize_run`) differentiate the assembled FEM residual (`lambda^T dR/dp`) for **all** parameters in one back-substitution.
- Supported leaf `objective` kinds: `eigenfrequency`, `effective_index`, `quality_factor`, `transmission`, `splitter_balance`, `capacitance`, `compliance`, `target_temperature`, `field_power`; compose multi-term / minimax goals with `weighted_sum` and `smooth_min`, and verify with `fd_check: true` (or `{step, params?}`).
- Topology optimization (`topology_density`) exposes flat `densities`, volume-weighted `raw_greyness` / `physical_greyness` / `vf_normalized_greyness`, `compliance_vf_normalized`, and stores `topology_density` readable via `result_field`/`field`/`export_results`; `mma` stops early via `ftol` (`function_tolerance`) or `xtol` (`step_tolerance`).
- For localized singularities, corners, or S_21 sensitivities, enable goal-oriented Dual-Weighted Residual (DWR) adaptation in `set_mesh`:
  `adapt_passes: 2`, `adapt_goal: "s21"` (or `"eigenvalue"`, `"compliance"`, `"flux"`), `retain_amr_data: true`.

## 2. Passive Multi-Port Macromodels (Vector Fitting + KYP)
- Export SPICE3 `.subckt` and Verilog-A `.va` behavioral netlists directly from solved 3D cavities (`CircuitRom`) or multi-port driven S-parameters (`DrivenPortData`) using `macromodel_export(path="net.sp", format="both")`.
- Uses normalized Relaxed Vector Fitting (e^{+j*omega*t}) with Schur/SVD conditioning and LHP pole stabilization.
- Global passivity across `[0, +inf)` is checked via Hamiltonian crossover eigenvalues and enforced when needed so `sigma_max(S(j*omega)) <= 1 + 1e-9`; Cayley-transformed positive-real balance certifies the KYP LMI and Youla spectral factor.

## 3. Sparse QMC -> PCE Surrogates & Sobol Indices
- Run low-discrepancy sampling via `sweep_run` with `sampling: { method: "sobol", n_samples: 32, seed: 42, parameters: [...] }` (`uniform` or `normal` marginals).
- Fit a sparse orthonormal Polynomial Chaos Expansion via `pce_surrogate(sweep=<id>, quantity="ems.eigenvalue[0].re")` (or inline `parameters`/`samples`/`values`).
- `pce_surrogate` uses Legendre (Uniform) and probabilists' Hermite (Normal) bases up to degree 16, computes closed-form mean, variance, and analytic first-order (`sobol_first`) & total-effect (`sobol_total`) Sobol' indices.
- **Smoothness guard**: Blatman–Sudret analytic leave-one-out `q2_loo` is checked against `min_q2_loo` (default `0.99`). Sharp resonances or discontinuous branches with `q2_loo < 0.99` refuse with an error (`strict_guard: true`) or return `certified: false` and `refusal_reason` (`strict_guard: false`) instead of returning an overconfident smooth surrogate; inspect near the peak directly or tighten the box.

## 4. ASME V&V 20 Epistemic vs. Aleatoric Rule
- Deterministic numerical bounds (GCI discretization error, DWR remainders, and PCE `epistemic_surrogate` LOO intervals) MUST remain strictly separate from physical stochastic parameter variance (`AleatoricEstimate`).
- Combined design margins (`UqQuantity.pbox`) are computed via outer probability-box envelope (`outer_pbox`), never summed in quadrature with epistemic intervals.
