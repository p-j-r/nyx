# ADR 0154: Default-Tier TOAR-NLEIGS, Dispersive Maxwell QNMs, and VVUQ CI Tiers

- **Date:** 2026-12-02
- **Status:** Accepted
- **Scope:** `femcore::{linalg::nleigs,pml}`, `nyx-ems::{qnm,cavity,mixed_ops,problem,lib}`, `.github/workflows/vvuq-ci.yml`, `tools/vvuq_ci.{sh,ps1}`

## Context

Following Phases 1–4 (`ADR 0150`–`0153`), the solver stack lacked two critical nonlinear eigensolve capabilities and full CI integration:
1. `femcore::linalg::nleigs` remained gated behind `--features extra-solvers` and materialized full length-`d * n` vectors in its Krylov basis (`O(ncv * d * n)` memory), without curl-curl nullspace deflation or saddle-point formulations for inhomogeneous dispersive media (`Re(eps) < 0`) and frequency-dependent rational PMLs.
2. `nyx-ems`'s 3D `cavity` study could only solve linearized/fixed-frequency PML eigenproblems, preventing true nonlinear complex-frequency Quasinormal Mode (QNM) extraction in dispersive Drude/Lorentz/Sellmeier/anisotropic resonators and radiating structures with unconjugated Sauvan/Lalanne normalization, complex mode volume $\tilde{V}_{\text{eff}}$, signed $Q = \operatorname{Re}f / (2\operatorname{Im}f)$ (preserving negative $Q$ for amplifying gain media), and Purcell enhancement $F_P$.
3. Tier 1/Tier 3 VVUQ CI gates did not yet cover the Phase 1–5 verification targets or `website/site-prep --check`.

## Decisions

1. **Default-Tier TOAR-NLEIGS (`femcore::linalg::nleigs`)**:
   - Promoted `femcore::linalg::nleigs` out of `#[cfg(feature = "extra-solvers")]` to the default solver tier (preserving BSD-2-Clause provenance).
   - Replaced full-length Krylov vector storage with compact TOAR Thick-Restart Krylov–Schur (`ToarBasis`, SVD compression on restart, Level-1 `BasisView` DGKS + Level-2 DGKS) using `O((ncv + d) * n)` memory with bit-exact `0-ULP` deterministic execution.
   - Added `NullspaceDeflation::projector` and `curl_curl_saddle_point_nep` (`SaddleMassTerm`) with `NleigsOptions::{nullspace_deflation, min_abs_lambda}` and `NleigsResult::{basis_rank, toar_compressed}` to deflate static zero-frequency curl-curl nullspace modes cleanly across dispersive media.
2. **Frequency-Dependent PML & Split-Term Dispersive Maxwell QNMs (`femcore::pml`, `nyx-ems::qnm`)**:
   - Added `pml_jacobian_scaled(..., freq_scale: C)` in `femcore::pml` and `EmPmlTable::eval_3d_scaled` in `nyx-ems::mixed_ops` so curvilinear and graded PML coordinate stretching scales rigorously with $\omega_0 / \omega$ under $e^{+j\omega t}$.
   - Added `crates/nyx-ems/src/qnm.rs` implementing split-term nonlinear Maxwell assembly (`DomainDispersion::{Constant, DrudeLorentz, Sellmeier, AnisotropicAxes}`), exact 3-axis rational PML splitting (`order == 0.0`) and spectral circle-DFT Taylor expansion with straight-cell quadrature for graded/curvilinear PMLs, saddle-point NLEIGS solve, same-domain containing-cell probe interpolation, unconjugated reaction bilinear form $N_m = -y_m^T T'(\tilde{\omega}_m) x_m / (\tilde{\omega}_m \mu_0)$ via `dotu`, complex $\tilde{V}_{\text{eff}}$, signed $Q$ with `amplifying` detection, and Purcell $F_P$.
   - Wired opt-in `DispersiveQnmConfig` and `domain_dispersions` into `Problem`, `Study::Cavity` decode/metadata (`dispersive`, `qnm_radius_frac`, `qnm_probe`, `qnm_dipole`), and `Ems::solve` / `solve_cavity` (refusing invalid parameters in `Problem::check_finite` and `decode`).
3. **VVUQ CI Tier 1 & Tier 3 Coverage (`.github/workflows/vvuq-ci.yml`, `tools/vvuq_ci.{sh,ps1}`)**:
   - Added `'website/site-prep/**'` and `'website/data/api.json'` to the CI `rust:` path filter.
   - Wired `website/site-prep --check` and Phase 1–5 classics verification tests into Tier 1 (`femcore` `nleigs`, `nyx-analysis` `macromodel_vf`/`pce_sobol`, `nyx-dfs` `heat_bdf2_order`/`conduction_adjoint`, `nyx-sms` `prestressed_modal`/`degenerate_subgradient`/`piezo_adjoints`, `nyx-ems` `degenerate_subgradient`/`dispersive_qnm`, `nyx-engine` `dwr_amr`/`phase4_macromodel_pce`) and added `NYX_THREADS={1,4}` determinism checks in Tier 3.

## Consequences & Verification

- `femcore --test linalg -- nleigs determinism` and `--features extra-solvers` pass (`9 passed`) with `r <= ncv + d + 2` compact TOAR basis rank and `0-ULP` determinism at `n = 8_500`.
- `nyx-ems --test dispersive_qnm` passes (all 4 tests across default, `NYX_THREADS=1`, and `NYX_THREADS=8`): Drude PEC cavity `< 0.5%` on $\tilde{\omega}$, `< 1%` on $\tilde{V}_{\text{eff}}$ and $F_P$, NIR Sellmeier PEC cavity, open Lorentz Fabry–Pérot slab with both `order=0` exact rational PML and `order=2` graded PML (`< 0.1%` vs closed form), gain medium signed $Q < 0$, `< 1e-10` nonlinear residual, `< 1e-9` match vs `beyn_contour`, and `Ems::solve` envelope integration.
- `physics_ems.v1.json` contract (`kernel_stage_api_is_public` + `"cavity"` metadata), `check_code_to_adr.sh`, CI script syntax checks, formatting, Clippy `-D warnings`, and cross-phase Phase 1–5 regression suites verify workspace compliance.
