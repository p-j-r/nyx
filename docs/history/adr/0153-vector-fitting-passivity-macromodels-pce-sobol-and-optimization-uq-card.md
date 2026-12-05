# ADR 0153: Vector Fitting Passive Macromodels, Guarded PCE-Sobol Surrogates, and Optimization & UQ Card

- **Date:** 2026-12-02
- **Status:** Accepted
- **Scope:** `nyx-analysis::{uq_core,uq,pce,macromodel,network,lib}`, `nyx-engine::{sweep,analyse,commands,guide,cards/optimization-uq,cards/nyx-instructions}`, `nyx-mcp::lib`

## Context

Following Phases 1–3 (`ADR 0150`–`0152`), users can synthesize multi-port microwave networks (`NetworkAnalysis`), run phononics/MEMS workflows, compute discrete adjoint sensitivities, and apply PML-aware DWR goal-oriented AMR (`adapt_goal`). Three workflow gaps remained for circuit co-simulation and design-under-uncertainty:
1. No exportable rational circuit macromodel (SPICE3 `.subckt` / Verilog-A `.va`) with continuous-frequency global passivity enforcement and formal KYP / Youla certification.
2. No sparse Polynomial Chaos Expansion (PCE) surrogate + analytic Sobol' sensitivity engine wired into QMC `sweep_run` results with a quantitative leave-one-out smoothness refusal guard and strict ASME V&V 20 epistemic/aleatoric separation.
3. No focused guide card synthesizing adjoints, DWR AMR, macromodeling, and QMC/PCE UQ workflows.

## Decisions

1. **Shared ASME V&V 20 Core Types (`nyx-analysis::uq_core`)**:
   - Extracted `EpistemicInterval`, `AleatoricEstimate`, `PBoxEnvelope`, `UqParameterSpec`, `UqQuantity`, and `outer_pbox` into `crates/nyx-analysis/src/uq_core.rs` and re-exported them through `uq.rs` and `lib.rs` so PCE surrogates and cQED UQ share identical probability-box semantics without duplication.
2. **Guarded Sparse PCE & Analytic Sobol' Indices (`nyx-analysis::pce`)**:
   - Supports `PceDistribution::Uniform` (orthonormal Legendre) and `PceDistribution::Normal` (orthonormal probabilists' Hermite) up to `max_degree <= 16` (`MAX_PCE_BASIS = 1024`) with hyperbolic multi-index truncation (`q_norm`).
   - Solves least squares deterministically via `femcore::linalg::faer_glue::thin_svd_uv_c64` (`0-ULP` thread invariance).
   - Evaluates Blatman–Sudret analytic $Q^2_{\text{LOO}}$ across candidate degrees, refuses non-smooth or resonant QoIs below `min_q2_loo` (default `0.99`, erroring under `strict_guard = true` and flagging `certified = false` + `refusal_reason` under `strict_guard = false`), extracts exact first-order (`sobol_first`) and total-effect (`sobol_total`) indices from normalized coefficients, and isolates surrogate LOO bounds strictly in `epistemic_surrogate` (`EpistemicInterval`).
3. **Relaxed Vector Fitting, Passivity Enforcement & Netlist Synthesis (`nyx-analysis::macromodel`, `network`)**:
   - Adopts the codebase $e^{+j\omega t}$ ($s = j\omega$) convention with frequency-normalized Fast Relaxed Vector Fitting (Householder QR channel compression + LHP-stabilized conjugate-paired pole relocation).
   - Certifies global passivity across $[0, \infty)$ using explicit and descriptor scattering Hamiltonian crossover eigenvalues ($\sigma_{\max}(S(j\omega)) = 1$) and enforces passivity via data-fit-weighted KKT active-set minimum-norm perturbation until $\sigma_{\max}(S(j\omega)) \le 1 + 10^{-9}$.
   - Transforms the Cayley impedance/admittance state-space to balanced Positive-Real CARE coordinates (`P_new = I`) and certifies passivity + Youla spectral factorization via `passivity::certify_kyp_and_youla_factor`.
   - Emits strictly passive `R, C, G` SPICE3 `.subckt` netlists and IEEE 1364-2005 Verilog-A `.va` modules, accompanied by an independent MNA netlist verifier (`verify_spice_subcircuit_s_matrix`), and wires optional `macromodel` fitting into `NetworkAnalysis`.
4. **Engine Commands & Guide Card (`nyx-engine`, `nyx-mcp`)**:
   - Retained `qmc_dims: Option<Vec<QmcParamDim>>` on `Sweep` so `pce_surrogate` fits directly from QMC `sweep_run` IDs (`Uniform`/`Normal`) as well as inline sample arrays.
   - Added `macromodel_export` (`Access::Expensive`, `path_guard`-confined for both primary output and `.va` sidecar in `format: "both"`) and `pce_surrogate` (`Access::Read`).
   - Added `crates/nyx-engine/cards/optimization-uq.md` (`< 3600` LF bytes) to `guide::TOPICS`, `nyx-instructions.md`, and `nyx-mcp`'s `api` tool schema.

## Consequences & Verification

- `nyx-analysis` lib + `tests/pce_sobol.rs` + `tests/macromodel_vf.rs` verify exact Ishigami/Hermite moments & Sobol' indices, high-$Q$ $Q^2_{\text{LOO}}$ refusal, coupled 2-port RLC `< 1e-4` VF RMS error, Hamiltonian active-bump passivity enforcement, KYP/Youla certification, independent SPICE MNA round-trip `< 1e-6`, and `0-ULP` bit-exact determinism across `NYX_THREADS=1` vs `8`.
- `nyx-engine` `guide::tests`, `tests/phase4_macromodel_pce.rs`, `path_guard`, `contracts`, `api_docs`, `layering`, `sweep`, `nyx-mcp --test contracts`, `site-prep --check`, `cargo clippy --workspace --all-targets -- -D warnings`, and `check_code_to_adr.sh` validate end-to-end execution, schema integrity, and governance.
