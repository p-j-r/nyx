# `nyx` Computer-Aided Superconducting Circuit Quantization & Integration Plan (V2 — EGM-Refined)

> **Reference Paper:** Sai Pavan Chitta, Tianpu Zhao, Ziwen Huang, Ian Mondragon-Shem, and Jens Koch, *"Computer-aided quantization and numerical analysis of superconducting circuits"*, *New J. Phys.* **24**, 103020 (2022) | [arXiv:2206.08320](https://arxiv.org/abs/2206.08320) (`scqubits.Circuit`).
> **Baseline:** `main` @ `d7f24c13` (`nyx` v0.3.1, Rust `1.99.1`, `faer 0.24.4`, 15 workspace crates, ADR `0149`, `engine_commands.v1.json` v`1.39`, `solve_result.v2.json` v`2.2`).
> **Methodology:** Formulated by comparing Chitta et al. (2022), its cited foundations, and 2022–2026 citing literature against `nyx` v0.3.1, then refined via an 8-persona Expert Group Meeting (EGM) + TRIZ + YAGNI adversarial audit against the live repository.

---

# PART I — Literature Comparison & 8-Persona EGM Evaluation Ledger

## 1. Chitta et al. (2022), Cited Foundations & 2022–2026 Citing Landscape vs. `nyx` v0.3.1

### 1.1 Reference Paper & Cited Foundations
- **Core 2022 algorithms (`scqubits.Circuit`):** Lumped-element YAML graph (`C`, `L`, `JJ`), BFS spanning tree + closure branches, node-flux Lagrangian, subcircuit coordinate classification (**periodic** superconducting islands $\theta_p$, **extended** $\theta_e$, **free** capacitive islands $\theta_c$ eliminated via Routhian/Schur, **frozen** inductive massless subcircuits $\theta_f$ eliminated linearly assuming no omitted JJ capacitances, and ungrounded $\Sigma$), charge / 7-pt FD discretized-$\varphi$ / harmonic-oscillator bases, purely harmonic generalized eigendecoupling, and recursive **Hierarchical Diagonalization (HD)** (`system_hierarchy`, `subsystem_trunc_dims`). Demonstrated on Fig. 2 (7-node mixed circuit), App. A.1 (**KITE**, Smith et al. *PRX* 2022), and App. A.2 (**5-node two-fluxonium + tunable coupler**, Weiss/Zhang 2022, compressing $110^4 \to 6^4 = 1296$).
- **Key foundations cited inside Chitta et al. (2022):** Yurke & Denker (1984), Devoret (1997), Burkard–Koch–DiVincenzo (2004/2005), Vool & Devoret (2017), Rasmussen et al. (2021), **You–Sauls–Koch (2019)** (*PRB* 99, 174512, irrotational gauge for $\dot\Phi_{\text{ext}}(t)$), **Kerman (2020)** (arXiv:2010.14929, HD + perturbative truncation corrections), **Ding et al. (2021)** (non-integer sparsity-optimizing $\mathbf{Z}$), **Nigg et al. (2012)** (BBQ), **Solgun et al. (2014)** (Brune multiport synthesis), **Minev et al. (2021)** (EPR), **Rymarz et al. (2021)** & **Parra-Rodriguez / Egusquiza (2021/2022)** (non-reciprocal & singular-$C$ constraints), **Riwar & DiVincenzo (2022)** (3D EM time-dependent flux), **Groszkowski & Koch (2021)** (`scqubits`), QuCAT / CircuitQ, and concurrent **`SQcircuit`** (Rajabzadeh et al., arXiv:2206.08319).
- **Post-2022 `scqubits.Circuit` additions (v3.0–v4.3):** Multi-harmonic junctions `JJ<n>` (`E_J1..E_Jn`, negative parameters), mutual inductance `ML`, `use_dynamic_flux_grouping=True` (irrotational gauge incl. capacitive loops), `NoisyCircuit` ($T_1$ capacitive/inductive/quasiparticle/charge-impedance/flux-bias-line + $1/f$ $T_\phi$ flux/charge/$I_c$ + $T_2$), pluggable sparse/GPU/JAX eigensolvers, and v4.3 `"LX"` branch tracking.

### 1.2 Key Advances from 2022–2026 Citing Literature
1. **Pure-Matrix Algebraic Congruence (`SQcircuit`, Rajabzadeh et al., *Quantum* 7, 1118, 2023; arXiv:2206.08319):** Replaces SymPy symbolic manipulation with direct matrix congruence on $(\mathbf{C}, \mathbf{L}^*, \mathbf{w}_k)$ decoupling harmonic vs. periodic charge modes.
2. **Differentiable Simulation & Gradient Optimization (`SuperGrad`, Wang et al., *Quantum* 9, 1722, 2025; Rajabzadeh et al., *Quantum* 10, 2249, 2026):** Implicit eigensolver gradients through HD for sweet-spot finding, $ZZ$ suppression, and inverse design.
3. **Higher-Order Josephson Harmonics (Willsch et al., *Nature Physics* 20, 815, 2024; arXiv:2302.09192):** Standard $\text{AlO}_x$ tunnel junctions contain percent-level $E_{J2}\cos(2\varphi), E_{J3}\cos(3\varphi)$ pinhole harmonics shifting higher anharmonicities and charge dispersion by $10\text{--}50\%$.
4. **Effective Block Diagonalization (`Pymablock`, Araya Day et al., *SciPost Phys. Codebases* 50, 2025; Xiao et al., arXiv:2304.13656):** Automated dressed-to-effective multi-qubit $ZZ, \chi_{ij}, \alpha_i, J_{ij}$ extraction without fragile bare-state heuristics.
5. **3D EM FEM → Circuit Quantization Bridge (`SQuADDS`, Shanto et al., *Quantum* 8, 1465, 2024; Ye et al. Palace workflow, arXiv:2511.09041; Park et al., arXiv:2410.24004; Labarca et al., *PRApplied* 22, 034038, 2024; Bakr & Wopalenski, arXiv:2601.04407, 2026):** Direct 3D FEM $\mathbf{C}$ & $\mathbf{L}/\mathbf{M}$ (with London kinetic inductance) + multi-port immittance $\mathbf{Y}(\omega)$ synthesis into non-perturbative cosine quantization — the unique capability bridging `nyx`'s 3D FEM to arbitrary superconducting circuits.
6. **Singular Circuits & Non-Reciprocal Symplectic Quantization (Rymarz & DiVincenzo, *PRX* 13, 021017, 2023; Parra-Rodriguez & Egusquiza, *PRB* 2022 & *Quantum* 8, 1466, 2024; Osborne et al., *PRX Quantum* 5, 020302, 2024):** Naive Kirchhoff elimination of massless nodes touching JJs gives unphysical Hamiltonians; physical parasitic-$C_p$ Born–Oppenheimer regularization is required. Non-reciprocal gyrators require Faddeev–Jackiw / Williamson symplectic reduction (restricted to non-compact manifolds unless gyration conductance is Dirac-quantized).
7. **Time-Dependent Flux & MIST Ionization (Bryon et al., *PRApplied* 19, 034031, 2023; Shillito et al., *PRApplied* 2022; Cohen et al., *PRX Quantum* 2023; Khezri et al., *PRApplied* 2023; Dumas et al., *PRX* 14, 041023, 2024):** Experimental proof of irrotational gauge; non-perturbative Floquet + `"LX"` branch tracking for readout ionization $\bar n_{\text{crit}}$ where 4th-order Kerr Taylor expansion fails completely.
8. **Inductively Coupled Heavy Fluxoniums (Zhang, Ding, Weiss, Huang, Chitta, Koch, Schuster, *PRX Quantum* 5, 020326, 2024):** Demonstrates multi-loop mutual inductance + HD + irrotational flux grouping in real multi-qubit coupler hardware.

### 1.3 Verified `nyx` v0.3.1 Baseline & Concrete Bugs Found
- **Standalone quantization is impossible today:** both `solve_run` and `analyse` unconditionally require a 2D/3D `Mesh` + `SolveResult` (`engine.rs:582-646`, `analyse.rs:64-72`).
- **`hamiltonian.rs` lacks general graphs:** hardcodes 1-level `1D port × linear cavity` Craig–Bampton with a dense `d_tot <= 4096` cap (`hamiltonian.rs:2146`), single $\cos\varphi$, no mutual/inductive coupling, no wavefunctions/matrix elements/derivatives, and bare-port Purcell $T_1$ only.
- **5 verified bugs in live `nyx-analysis`:**
  1. **`BUG-01`** (`crates/nyx-analysis/src/hamiltonian.rs:1299, 1522-1539`): `normal_fock` subtracts `-0.5 * ej * cos(phi_ext) * phi_j^2` while `epr.rs:438-446` linearizes with bare $L_J^{-1} \propto E_J$, leaving $+\frac{1}{2}E_J(1-\cos\varphi_{\text{ext}})\hat\phi_j^2$ error (plus skipped floor subtraction when `e_j_hz <= 0` uses `ej_floor = 1e6`).
  2. **`BUG-02`** (`crates/nyx-analysis/src/hamiltonian.rs:654-996, 2085-2092`): `craig_bampton` never projects passive/mutual port stiffness $T_p^\top (K_r/\mu_0) T_p$ into `LinearCbDecomposition` or off-diagonal $\hat\phi_j\hat\phi_k$ couplings (and gates Guyan relaxation on `rom.r_static > 0`).
  3. **`BUG-03`** (`crates/nyx-analysis/src/uq.rs:638`): `shift_rom_port_capacitance` checks `rom.c_port_f.len() == nl_idx.max(1)` instead of `nl_indices.len()`, silently skipping capacitance perturbation on **all** nonlinear ports whenever `n_nl >= 2` and `c_port_f.len() == n_nl != ports.len()`.
  4. **`BUG-04`** (`crates/nyx-analysis/src/capacitance.rs:1057-1062, 347-366`): 2-pad $C_{\text{eff}}$ takes `.abs()` before differencing (corrupts positive non-Stieltjes overshoot); `:347-366` masks `has_neg_row_sum` warning when intentional FR-31 `raw_offdiag_pos_ratio > 0.05` skips Stieltjes projection.
  5. **`BUG-05`** (`crates/nyx-analysis/src/network.rs:512-544, 271`): `invert_complex_matrix` silently returns zero/partial columns on singular failure instead of `Err`; `NetworkParams::from_json` rejects `0.0` / `"short"` / `"open"` despite Schur supporting short/open terminations.

---

## 2. 8-Persona EGM Audit Matrix & Verdict Scorecard

| Persona | Verdict on V1 | Findings | Decisive P0 Blockers & Refinements Adopted in V2 |
|---|---|---|---|
| **`egm-codebase-details`** | `Conditional-Go` | 5 P0, 4 P1, 2 P2 | Caught `lobpcg.rs:151` & `chebfsi.rs:140` taking `&Csr<T>` (not `LinearOperator<T>`); caught `nyx-analysis` lacking direct `faer` dep & `thin_svd_uv_c64` being `pub(crate)`; exposed `BUG-01` `ej_floor` edge case, `BUG-03` affecting all `n_nl >= 2` ports, and `BUG-04` intentional FR-31 semantics. |
| **`egm-design`** | `Conditional-Go` | 7 P0, 5 P1, 3 P2 | Proved SQcircuit congruence on raw $(\mathbf{C}_{ee}, \mathbf{L}^*_{ee})$ fails when $\mathbf{C}_{pe}\ne 0$ (must use Schur $\mathbf{C}_{ee} - \mathbf{C}_{ep}\mathbf{C}_{pp}^{-1}\mathbf{C}_{pe}$ + $|\det\mathbf{Z}_{pp}|=1$); proved unpreconditioned `krylov_schur` stalls ($\gamma\sim 3.5\times 10^{-6}$) & divides by `theta.norm()` at $\theta=0$; proved $4\pi$-periodic QP $\sin(\hat\varphi/2)$ fails in $2\pi$ charge basis; exposed `BUG-02` `port.e_l_hz` $2\times$ double-count & transmon misclassification trap; proved multi-port Brune creates singular $\mathbf{L}_{\text{br}}$ and gyrators have a Dirac-quantization obstruction on compact $S^1$. |
| **`egm-impl-readiness`** | `No-Go` | 6 P0, 5 P1, 2 P2, 11 forks | Proved `prelude.nys` `nyx.Circuit` is overwritten by `trace.rs:44-77` and hard-rejected by `lint.rs`, `stubs.rs`, `highlight.rs`, and `nyx-mcp --read-only`; exposed `export_h5`/`export_path` `path_guard` & `--read-only` sandbox bypass; caught sync `d=500,000` freezing single-threaded `nyx-mcp`; caught `sens::match_modes` panicking on rectangular matrices (`sens.rs:188`); closed all 11 open forks. |
| **`egm-zoom-out`** | `Conditional-Go` | 6 P0, 3 P1, 2 P2 | Cut `femcore` bloat (keep HNF/SNF, congruence, `KronSumOperator` inside `nyx-analysis::circuit`); cut `prelude.nys` OOP classes; deferred Phase 5 (Floquet/MIST, Gyrators, GUI) to Post-Core Roadmap; cut order-4 recursive Sylvester SW (keep ~60-LOC Löwdin); cut Sternheimer/opt wiring (keep HF + SOS 2nd derivs); cut 7-pt FD (keep HO + Sinc-DVR); cut dynamic `"auto"` HD re-partitioning; cut multi-port VF/Brune. |
| **`egm-inventive-catalyst`** | `Conditional-Go` | 9 TRIZ resolutions | Invented Factorized Operator Monomial IR; 3-stage Block-Triangular Unimodular-Congruence Shear; Shifted Diagonally-Preconditioned Matrix-Free LOBPCG; discovered `ImageProm` in `nyx-ems/src/driven.rs:1873` already builds congruence-passive `(K_r,C_r,M_r,B_r)`; invented Dual-Parity $n_g+\frac{1}{2}\mathbf{m}_b$ QP inner product; invented `Engine::circuit_runs` handle + `circuit_inspect` + `circuit_export(..., path)`. |
| **`egm-comprehension`** | `No-Go` | 6 P0, 7 P1, 4 P2 | Surfaced active factor-of-2 $\chi$ mismatch already in repo (`capacitance.rs:1492` half-shift vs `hamiltonian.rs:357` full cross-Kerr); caught `Engine::results["dfs"]` single-slot overwrite requiring `stash_result` (`cap_slot`/`ind_slot`); pinned SI Hz, $E_C=e^2/(2C)$, $[\hat\varphi,\hat n]=+i$, worker build prereqs, and dual-audience §0 Glossary. |
| **`egm-structural`** | `No-Go` | 4 P0, 6 P1, 2 P2 | Caught `cards/cqed.md` at `3,481 / 3,600` bytes (`guide.rs:27-34`, only 118 bytes left); caught Phase 6 ADR `0149` / `CODE_TO_ADR.md` deferral breaking Tier 1 CI in Phase 1; caught orphaned `G6`, double-mapped Hungarian tracking, `app` `colour_literals.rs` ratchet, and missing `vvuq-ci.yml` Tier 3 wiring. |
| **`egm-style`** | `No-Go` | 6 P0, 5 P1, 3 P2 | Falsified `">10x faster"` claim on `uq.rs` (FD is only `1.9%` of `512`-sample MC); corrected broken path & scope of `benchmarks/validation/cqed_scqubits_tls.json` + `validation_cqed_tls_scqubits.rs`; enforced ASME V&V 20 `AND` rules, $L_\infty$ norms, safe denominator floors, $E_0=0$ guards, two-cutoff $u_{\text{num}}$, and evidence-bounded phrasing. |

---

## 3. Binding Architectural Decisions, YAGNI Cuts & TRIZ Resolutions

| # | Binding Decision in Plan V2 | Replaces V1 Draft / Resolves Fork | Justification |
|---|---|---|---|
| **D1** | **Preserve 15-Crate `ALLOWED` DAG & Keep `femcore` Circuit-Free:** Add ONLY 3 general primitives to `femcore::linalg`: (a) `sens::hungarian_rectangular`, (b) generalize `lobpcg` from `&Csr<T>` to `LinearOperator<T> + ?Sized`, (c) `pub driver::dense::{thin_svd_f64, pinv_f64}`. Keep `i128` HNF/SNF, congruence, `KronSumOperator`, and 1-port Lanczos Cauer/Foster inside `nyx-analysis::circuit`. Leave `chebfsi` gated behind `extra-solvers`. | Cuts `femcore::linalg::{integer, congruence, rational, kron_op}` and `chebfsi` promotion | Zero `femcore` bloat/rebuild tax; eliminates `lobpcg` compile blocker and `sens::match_modes` panic. |
| **D2** | **3-Stage Block-Triangular Unimodular-Congruence Transform:** (1) `i128` HNF/SNF ($\mathbf{U}\in GL(N,\mathbb{Z})$) separating $(\Sigma, \theta_{\text{frozen}}, \theta_{\text{free}}, \theta_p, \theta_e)$ + linear elimination of purely-inductive $\ker\mathbf{C}$ (refuse or `RegularizeParasitic(C_p)` if touching a JJ per Rymarz–DiVincenzo 2023) + Routhian/Schur elimination of $\theta_{\text{free}}$; (2) upper-triangular shear $\tilde{\boldsymbol{\theta}}_p = \boldsymbol{\theta}_p + \mathbf{C}_{pp}^{-1}\mathbf{C}_{pe}\boldsymbol{\theta}_e$ (preserves $\tilde{\mathbf{n}}_p=\mathbf{n}_p\in\mathbb{Z}^{n_p}$ and $2\pi$-periodicity; enforce $|\det\mathbf{Z}_{pp}|=1$ on custom $\mathbf{Z}$); (3) SQcircuit `dense_gen_eigh` strictly on $(\mathbf{C}_{ee}^{\text{Schur}}, \mathbf{L}^*_{ee})$. | Fixes failure when $\mathbf{C}_{pe}\ne 0$ | Exact harmonic decoupling AND exact integer charge periodicity simultaneously. |
| **D3** | **Factorized Operator Monomial IR + Preconditioned Shifted LOBPCG:** Represent $H(\boldsymbol{\lambda}) = \sum \alpha_{ab}(\boldsymbol{\lambda})\hat O_a\hat O_b - \sum E_{J,b,m}\cos(m(\mathbf{c}_b^\top\hat{\boldsymbol{\theta}}+\varphi_{e,b}))$ with cached 1D atoms $\hat U_{k,b,m}$. Solve $d \le 1024$ via dense `faer` `hermitian_eig` (`Par::Seq`, `0-ULP`); solve $1024 < d \le 65{,}536$ via shifted diagonally preconditioned `lobpcg` on $H + \sigma I \succ 0$ with $M^{-1}=(\operatorname{diag}(H)+\sigma-\mu_0)^{-1}$ and `KronSumOperator` parallelized over disjoint output rows (`femcore::linalg::par::chunk_map`). | Replaces unpreconditioned `krylov_schur` & cuts SymPy/CAS | Collapses $\kappa \sim 10^6 \to O(10)$ without sparse LU while preserving Tier A `0-ULP` determinism. |
| **D4** | **2 Extended Bases (`harmonic` default + `sinc_dvr`), Explicit HD + Löwdin, HF + SOS Gradients:** Cut 7-pt FD, dynamic `"auto"` HD re-partitioning, order-4 recursive Sylvester SW, and Sternheimer/opt wiring. Ship `harmonic` + `sinc_dvr`, explicit `system_hierarchy` + static harmonic-leaf default, non-perturbative Löwdin canonical projection ($\lambda_{\min}(S)\ge 10^{-4}$), and HF 1st + SOS 2nd derivatives. | Closes forks #7, #8, #10; cuts ~1,300 LOC of complexity | Higher accuracy near avoided crossings, zero mid-sweep discontinuities, full sweet-spot support. |
| **D5** | **Bridge B via `ImageProm` Export + Direct `CircuitRom` State-Space + 1-Port Lanczos Cauer/Foster:** Export `ImageProm`'s congruence-passive `(K_r, C_r, M_r, B_r)` from `nyx-ems/src/driven.rs:1873` as `CircuitRom`; ingest `CircuitRom` directly as exact passive linear modes; scope rational synthesis to 1-port Lanczos-tridiagonalized Foster/Cauer + PSD-projected Foster on `DrivenPortData` $\text{Im}\,\mathbf{Y}(\omega)$. Defer multi-port VF/Brune to `v1.2`. | Cuts fragile multi-port VF + Hamiltonian passivity enforcement + singular-$\mathbf{L}$ Brune | Zero fitting error, zero passivity violation on ROMs. |
| **D6** | **Plain-Dict Engine Commands, Handle + `path_guard` Discipline, & `cards/cqed.md` Budget:** Cut `prelude.nys` OOP classes. Ship `circuit_quantize` (`Access::Read`, sync cap `d <= 65_536`, `< 16 KiB` summary + LRU `handle` in `Engine::circuit_runs`), `circuit_sweep` (`JobRunner` + `POLLABLE` + `wait: bool`), `circuit_inspect(handle, query)` (`Access::Read`), and `circuit_export(handle, path, format)` (`Access::Expensive`, guarded `"path"` in `PATH_ARGS`). Fold FEM ingestion into optional `from_fem` using `stash_result` slots. Compact `cards/cqed.md` (`< 3,600` B). | Fixes `prelude.nys` breakage, `export_h5` bypass, MCP truncation, single-slot `dfs` overwrite, & `cards/cqed.md` overflow | Auto-propagates to `stubs`/`lint`/`highlight`/`nyx-mcp` with zero security regressions. |
| **D7** | **Dual-Parity $4\pi$-Periodic Quasiparticle $\sin(\hat\varphi_b/2)$:** Lazily solve partner parity sector $\mathcal{H}(\mathbf{n}_g + \frac{1}{2}\mathbf{c}_p)$ in the same compact basis and compute inter-parity $\langle f^{(o)}|\sin(\hat\varphi_b/2)|i^{(e)}\rangle$ (Catelani 2011). | Fixes $4\pi$ branch-cut bug | Exact parity-switching $T_{1,\text{qp}}$ with zero $2^{n_p}$ Hilbert blowup. |
| **D8** | **Defer Phase 5 to Post-Core Roadmap (`v1.1`–`v1.3`):** Core delivers Phases 0–4. Defer Floquet/MIST (`v1.1`), Non-Reciprocal Gyrators + multi-port VF (`v1.2`), and generic `crates/app` Analysis GUI panel (`v1.3`). | Cuts ~40% of LOC/risk from Core V2 | Core lands cleanly with every phase passing Tier 1 CI independently. |

---

# PART II — Authoritative Phased Engineering Specification

## §0. Canonical Units, Sign Conventions, Prerequisites & Dual-Audience Glossary

### 0.1 Canonical Physics & Unit Conventions
- **Strict SI Internals & Outputs:** `*_Hz` (linear frequency $E/h$), `*_F`, `*_H`, `*_ohm`, `*_S`, `*_s`, `*_K`, `*_rad`, `*_phi0`. Convenience boundary inputs MUST use explicit unit-suffixed keys (`e_c_Hz` or `e_c_GHz`, rejecting unsuffixed keys) and normalize immediately to SI `Hz`.
- **Fundamental Constants & Operators:** $\Phi_0 = h/(2e)$, $\varphi_0 = \Phi_0/(2\pi) = \hbar/(2e)$, canonical commutator $[\hat\varphi_k, \hat n_j] = +i\delta_{kj}$ ($q = 2e\,n$).
- **Charging & Inductive Energy:** Single-electron charging energy $E_C/h = e^2/(2Ch)$, $H_C/h = 4(\hat{\mathbf{n}}-\mathbf{n}_g)^\top \mathbf{E}_C (\hat{\mathbf{n}}-\mathbf{n}_g)$ with $(\mathbf{E}_C)_{ij}/h = \frac{e^2}{2h}(\mathbf{C}^{-1})_{ij}$; inductive energy $E_L/h = \varphi_0^2/(hL)$.
- **Multi-Harmonic Josephson Potential (`JJ<n>`):** $U_J(\hat\varphi)/h = -\sum_{m \ge 1} E_{J,m}\cos\bigl(m(\hat\varphi - \varphi_{\text{ext}})\bigr)$ (`E_{J,m}` in Hz, allowing negative $E_{J,m}$ per Willsch et al. 2024; `phi_ext_rad = 2*pi*flux_phi0`).
- **Anharmonicity & Cross-Kerr:** `alpha_Hz` $= f_{12} - f_{01}$; `chi_matrix_Hz[a][b]` $= (E_{11} - E_{10} - E_{01} + E_{00})/h$ = full cross-Kerr ($2\chi_{\text{disp}} = J_{ZZ}$, matching `hamiltonian.rs:357` and `epr.rs:773`; note `capacitance.rs:1492` keeps legacy half-shift `chi_Hz`).
- **Decay Rates & Detailed Balance:** $\omega_{if} = 2\pi(f_i - f_f)$; emission ($\omega_{if}>0$) $\propto \coth(\hbar\omega_{if}/2k_B T) + 1$, absorption ($\omega_{if}<0$) $\propto \coth(\hbar|\omega_{if}|/2k_B T) - 1$; finite $T=0$ limit; unsaturated TLS $\tanh\cdot\coth = 1$ vs constant-$\tan\delta$ bosonic $\coth$; $1/f$ PSD $S_\lambda(\omega) = 2\pi A_\lambda^2/|\omega|$ with explicit $(\omega_{\text{ir}}, \omega_{\text{uv}}, t_{\text{exp}})$; $1/T_2 = 1/(2T_1) + 1/T_\phi$.

### 0.2 Mandatory Build, Formatting & Governance Prerequisites
- Worker pre-builds: `cargo build --release -p nyx-script`, `-p nyx-engine --bin nyx-worker`, `-p nyx-connect --example fake_mcp`.
- ADR 65 7-crate format check: `cargo fmt --check -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems -p nyx-analysis -p nyx-engine`.
- Workspace clippy (`-D warnings`), `bash docs/architecture/check_code_to_adr.sh`, `nyx-engine --lib guide`, `layering`, `contracts`, `api_docs`, `path_guard`, `nyx-physics --test contracts` (Miri-clean), `femcore --test contracts --test linalg_contract`, `nyx-script --test contract`, `nyx-mcp --test contracts`.

### 0.3 Concise Dual-Audience Glossary
- **`CircuitRom` / `ImageProm`:** Passive reduced-order state-space `(k_r, c_r, m_r, b_r, c_port_f)` from `nyx-ems`.
- **`ALLOWED` DAG (`layering.rs`):** 15-crate dependency graph (`nyx-analysis` -> `["nyx-physics", "femcore"]`).
- **Tier A `0-ULP` / `Par::Seq`:** Bitwise equality across `NYX_THREADS={1,4}` (`NYX_FACTOR_THREADS=1`), enforced by `Par::Seq` ($n \le 1024$) and fixed-chunk `femcore::linalg::par::chunk_map`.
- **`path_guard` & `PATH_ARGS`:** Confines `["path", "folder", "workspace", "checkpoint_path"]`; `Access::Read` never writes files.
- **Prager–Synge / ASME V&V 20 P-Box:** Strict separation between deterministic `EpistemicInterval` and statistical `AleatoricEstimate`; `AND` validation rule requiring finite outputs, tolerance bound, and $|E| \le k\sqrt{u_{\text{num}}^2 + u_{\text{input}}^2 + u_D^2}$.
- **`stash_result`:** Saves named `SolveResult` snapshots (`cap_slot`, `ind_slot`) across multi-study `dfs`/`ems` solves.
- **HNF / SNF & Unimodular Shear:** Integer Hermite/Smith Normal Form ($\mathbf{U}\in GL(N,\mathbb{Z})$) + Schur shear preserving $2\pi$-periodicity while decoupling harmonic extended modes.
- **Irrotational Gauge / HD / Löwdin:** Capacitance-weighted $\mathbf{B}$ cancelling $\dot\Phi_{\text{ext}}(t)$ kinetic coupling; recursive `SubsystemTree` diagonalization; symmetric orthogonalization $U_{\text{eff}} = (P^\top V_P)(V_P^\top P P^\top V_P)^{-1/2}$.

---

## §1. Phased Execution Plan (Phases 0–4)

### Phase 0: Critical cQED Bug Fixes & Rectangular Hungarian State Labeling
- `femcore/src/linalg/sens.rs`: add `pub fn hungarian_rectangular(cost: &[Vec<f64>]) -> Vec<usize>` (`n_rows <= n_cols`).
- `BUG-01` (`hamiltonian.rs:1299, 1522-1539`): fix `quad_scale = -0.5 * ej`, keep floor subtraction when `e_j_hz <= 0`, warn when `phi_ext_rad != 0` in `normal_fock`.
- `BUG-02` (`cqed.rs`, `rom.rs`, `hamiltonian.rs:654-996, 2085-2450`): add `RomPort::dc_shunted` (`physics_api` `1.9`), separate passive $K_r/\mu_0$ from `inv_lp`, unconditional Guyan relaxation of $T_p$, single `port.e_l_hz` diagonal addition with open-transmon curl-noise guard, project $\hat\phi_j$ and assemble off-diagonal $\hat\phi_j\hat\phi_k$ couplings.
- `BUG-03` (`uq.rs:638`): `rom.c_port_f.len() == nl_indices.len()`.
- `BUG-04` (`capacitance.rs:1057-1062, 347-366`): replace `.abs()` with `-c_red[...]`, emit `has_neg_row_sum` warning without breaking FR-31 `> 0.05` skip semantics.
- `BUG-05` (`network.rs:512-544, 271`): return `Result<Dense<C64>, Error>` on singular pivot; accept `0.0`, `"short"`, `"open"` in `terminations_ohm`.
- Upgrade `label_spectrum_bipartite` (`hamiltonian.rs:237-404`) to `hungarian_rectangular`.

### Phase 1: Pure-Rust General Circuit Quantization Core, Multi-Level HD & Standalone Engine API
- `femcore/src/linalg/lobpcg.rs`: generalize `a: &Csr<T>` to `a: &(impl LinearOperator<T> + ?Sized)`.
- `femcore/src/linalg/driver/dense.rs`: expose `pub fn thin_svd_f64` & `pub fn pinv_f64` (`Par::Seq <= 1024`), fix stale `512` docstrings.
- `nyx-physics/src/circuit.rs`: `CircuitSpec`, `CircuitBranch` (`Capacitor`, `Inductor`, `Junction` w/ `JJ<n>` harmonics), `MutualInductance`, `FluxGrouping`, `SingularPolicy`, `SubsystemTree`, `CircuitBasisConfig`, `validate_circuit_spec`.
- `nyx-analysis/src/circuit/{mod,integer,graph,transform,basis,ir,kron_op,assemble,hd,effective,report}.rs`: `i128` HNF/SNF, spanning tree + You–Sauls–Koch irrotational gauge, 3-stage block-triangular unimodular-congruence transform, Rymarz–DiVincenzo singular-$\mathbf{C}$ guard, Charge + Harmonic + Sinc-DVR bases, Factorized Operator Monomial IR, dense `faer` `Par::Seq` ($d\le 1024$) + shifted diagonally preconditioned `lobpcg` over `KronSumOperator` ($d\le 65{,}536$), recursive `SubsystemTree` HD, Unitary Löwdin projection + `hungarian_rectangular`, compact matrix elements, HF 1st + SOS 2nd derivatives, parallel 1D/2D sweep.
- `nyx-engine/src/{circuit,commands,engine}.rs`: bounded LRU `circuit_runs` + 4 plain-dict commands (`circuit_quantize`, `circuit_sweep` [`JobRunner` + `POLLABLE`], `circuit_inspect`, `circuit_export(..., path)`). Compact `cards/cqed.md` (`< 3,600` B). Create ADR `0149`, update `ADR_INDEX.md`, `CODE_TO_ADR.md`, `VERSIONS.md`, `docs/api/`.

### Phase 2: First-Principles 3D FEM ↔ Circuit Quantization Bridge
- `nyx-ems/src/driven.rs:1873`: export passive `ImageProm` `(K_r, C_r, M_r, B_r)` as optional `CircuitRom` scalar on lumped-port `Study::Driven`.
- `nyx-analysis/src/circuit/{foster,fem_bridge}.rs`: generalized-eigenmode Foster embedding for `CircuitRom`; symmetric Lanczos/Stieltjes Cauer synthesis + PSD-projected Foster for `DrivenPortData`; `CapacitanceMatrixData` + `InductanceMatrixData` + `CircuitRom` -> `CircuitSpec` bridge (ground/floating rules, non-double-counting `c_j_f`, 2D H/m `length_m`, parasitic-$\mathbf{C}$ regularization).
- `nyx-analysis/src/hamiltonian.rs` (`basis = "circuit_hd"`) & `nyx-engine/src/{analyse,circuit,commands}.rs` (`from_fem` with `cap_slot`/`ind_slot`/`em_slot`).

### Phase 3: Unified First-Principles Decoherence Engine ($T_1, T_\phi, T_2$) & UQ Upgrade
- `nyx-analysis/src/circuit/noise.rs`: FGR $T_1$ (capacitive/3D FEM TLS via `tls_slot`, inductive/BCS, dual-parity $4\pi$ quasiparticle $\sin(\hat\varphi/2)$, multi-port Purcell $\mathbf{v}_{if}^\dagger \operatorname{Re}[\mathbf{Y}_{\text{env}}]\mathbf{v}_{if}$, flux/charge lines) + $T_\phi$ ($1/f$ flux/charge/$I_c$ w/ 1st+2nd derivs, shot noise) + $T_2$.
- `nyx-analysis/src/uq.rs`: Hellmann–Feynman linearized sensitivities (`n_samples = 0` avoids $2n_v$ solves; exact MC default preserved), Ambegaokar–Baratoff spread, correlated cross-domain MC seeds into $T_{1,\text{TLS}}$, ASME V&V 20 Prager–Synge epistemic propagation.

### Phase 4: VVUQ Certification Suite, Tier A Determinism & Tier 3 CI Wiring
- `benchmarks/validation/circuit_chitta2022.json` & `crates/nyx-analysis/tests/circuit_vvuq.rs`: ASME V&V 20 `AND` checks (with two-cutoff $u_{\text{num}}$ and $E_0=0$ guards) for Transmon Mathieu, KITE, 5-node fluxonium-coupler HD, Fig. 2 7-node, Willsch `JJ3`, Bryon irrotational gauge, Rymarz singular-$\mathbf{C}$, and end-to-end FEM -> circuit + TLS.
- Tier A `0-ULP` determinism (`NYX_THREADS=1` vs `4`, `NYX_FACTOR_THREADS=1`) on dense & matrix-free LOBPCG.
- Wire `circuit_vvuq` into `.github/workflows/vvuq-ci.yml` and `tools/vvuq_ci.{sh,ps1}`; finalize ADR `0149` and `CODE_TO_ADR.md`.

---

## §2. Explicit Post-Core Roadmap (`v1.1`–`v1.3`)
- **`v1.1` (`G11`):** Floquet/MIST (`circuit/floquet.rs`) — time-sliced Magnus-4 / split-operator $U(T)$ in $H_0$ eigenbasis + `dense::schur` + Dumas `"LX"` branch tracking for $\bar n_{\text{crit}}$.
- **`v1.2` (`G12`):** Non-reciprocal gyrators (`circuit/symplectic.rs`, Faddeev–Jackiw + Williamson on extended Darboux-Fock manifolds, rejecting unquantized compact $S^1$ gyrators) + multi-port VF/Brune for Touchstone `.sNp`.
- **`v1.3` (`G13`):** `crates/app` generic Analysis panel (`CircuitView` + `Msg::CircuitDone` + `egui_plot` using `theme::*` tokens only, `colour_literals` = 0) + standalone circuit HDF5 export.

---

## §3. Master Traceability Matrix

| ID | Anchor | Owner Phase | Files | Contract / ADR | Exit Gate |
|---|---|---|---|---|---|
| `BUG-01..05` + `sens` | `hamiltonian.rs`, `uq.rs`, `capacitance.rs`, `network.rs`, `sens.rs` | Phase 0 | `femcore/linalg/sens.rs`, `nyx-physics/cqed.rs`, `nyx-ems/rom.rs`, `nyx-analysis/{hamiltonian,uq,capacitance,network}.rs` | `physics_api` `1.9` | Unit regressions + existing cQED tests + T1 |
| `G1..G6, G8, G9` | Chitta 2022, SQcircuit 2023, Willsch 2024, Bryon 2023, Rymarz 2023 | Phase 1 | `femcore/linalg/{lobpcg,driver/dense}.rs`, `nyx-physics/circuit.rs`, `nyx-analysis/circuit/*`, `nyx-engine/{circuit,commands,engine}.rs`, `cards/cqed.md` | ADR `0149`, `CODE_TO_ADR`, `engine_commands` `1.40`, `script_api` `1.7` | Mathieu `<1e-10`, KITE `<=1e5 Hz`, 5-node `<=1e4 Hz`, Bryon `<1e-12`, LOBPCG `<1e-11`, JSON `<=48 KiB`, `guide <3600 B`, Miri, T1 |
| `G7` | SQuADDS 2024, Bakr 2026, `prom.rs:710` | Phase 2 | `nyx-ems/driven.rs`, `nyx-analysis/{circuit/{fem_bridge,foster}.rs, hamiltonian.rs}`, `nyx-engine/{analyse,circuit,commands}.rs` | `CODE_TO_ADR`, `engine_commands` `1.41` | `ImageProm` passivity `<=1e-12`, Foster `<1e-10`, `cqed_scqubits_tls.json` `circuit_hd`, `cap_slot+ind_slot` e2e, T1 |
| `G10` | `NoisyCircuit`, Catelani 2011, `tls.rs`, `uq.rs` | Phase 3 | `nyx-analysis/{circuit/noise.rs, uq.rs}`, `nyx-engine/{analyse,circuit,commands}.rs` | `CODE_TO_ADR`, `engine_commands` `1.42` | Detailed balance `<1e-12`, $T_1$ `<1e-10`, QP `<1e-6`, sweet-spot $T_\phi$, Prager–Synge isolation, T1 |
| VVUQ & CI | `vvuq-ci.yml`, `VVUQ_VERIFICATION_PLAN_EGM_REFINED.md` | Phase 4 | `benchmarks/validation/circuit_chitta2022.json`, `nyx-analysis/tests/circuit_vvuq.rs`, `.github/workflows/vvuq-ci.yml`, `tools/vvuq_ci.*` | Finalize ADR `0149` & `CODE_TO_ADR` | ASME VV20 `AND` suite + `0-ULP` `NYX_THREADS={1,4}` + full T1/T2/T3 |
| `G11..G13` | Dumas 2024, Parra-Rodriguez 2024, `app` | `v1.1`–`v1.3` | `circuit/{floquet,symplectic}.rs`, `app/src/*` | Future ADRs | Deferred |
