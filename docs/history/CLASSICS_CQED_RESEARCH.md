# Deep-Classics Literature Report for Superconducting Circuit Quantization & cQED in `nyx`

> **Scope:** Evaluation of foundational pre-2002 mathematical, network-theoretic, analytical-mechanics, quantum-chemistry, and quantum-information papers against `nyx` (`v0.3.1`, [ADR 0149](adr/0149-computer-aided-circuit-quantization.md)).  
> **Companion cross-domain catalog:** Classic ideas relevant to photonics, FDTD/DGTD, EME, MEMS/piezo, BEM/thermal, nonlinear optics, meshing, and core HPC solvers are documented in [CLASSICS_CROSS_NYX_IDEAS.md](CLASSICS_CROSS_NYX_IDEAS.md).

---

## 1. Executive Summary & Precedent in `nyx`

A striking pattern across modern cQED software and papers (2019–2025) is that the hardest scaling, gauge, synthesis, decoupling, and error-certification bottlenecks were often solved decades earlier—in forms cleaner and more general than their modern specializations.

`nyx` already derives major competitive differentiation from pre-1960 classics:

| Classic Foundation | Year | `nyx` Adoption | Concrete Advantage Unlocked |
| :--- | :---: | :--- | :--- |
| **Hermite / Smith** (HNF / SNF) | 1851 / 1861 | ADR 0149 (`circuit/integer.rs`) | Exact unimodular mode separation over `i128` (`0-ULP`) |
| **Stieltjes–Padé** continued fractions | 1892 / 1894 | ADR 126 (`analysis/capacitance.rs`) | Monotonic capacitance extrapolation bounds |
| **Prager–Synge** hypercircle theorem | 1947 | ADR 120 (`femcore::rt`, `nyx-dfs::electro`) | Exact two-sided $H(\mathrm{div})$ electrostatic energy/capacitance bounds |
| **Löwdin** partitioning / symmetric orthogonalization | 1951 / 1955 | ADR 0149 (`circuit/effective.rs`) | Non-perturbative least-action unitary effective Hamiltonians |
| **Kuhn** Hungarian assignment | 1955 | ADR 0149 (`femcore::linalg::sens`) | Optimal bipartite bare-to-dressed state labeling |
| **Mattis–Bardeen** BCS surface impedance | 1958 | ADRs 104, 109, 127, 149 | First-principles superconducting loss and thermal quasiparticle rates |

### Four Hard Filtering Gates

Every classic candidate below was filtered through four strict criteria:

1. **Genuine Gap or Multiplier:** Must either unlock a capability `nyx` (`v0.3.1` + ADR 0149) currently lacks, or yield a major speedup, dimension reduction, or mathematical rigor upgrade.
2. **Pure Rust & Tier A `0-ULP` Fit:** Must operate deterministically inside `nyx`'s 15-crate `ALLOWED` DAG (ADR 26) without Python dependencies (ADR 13) or thread-count nondeterminism (ADR 11).
3. **ASME V&V 20 Verifiability:** Must admit independent analytical or convergent cross-checks (ADR 131–133).
4. **Clear Edge Beyond Existing Tools:** Must deliver capabilities absent from `scqubits`, `SQcircuit`, and standard commercial FEM workflows.

---

## 2. Seven-Pillar Classic Literature Mining (14 High-Leverage Gems)

### Pillar 1 — Lattice Geometry & Unimodular Reduction

#### 1. Lenstra–Lenstra–Lovász (LLL) & Seysen Integer Basis Reduction
* **Classic Citation:** A. K. Lenstra, H. W. Lenstra Jr., and L. Lovász, *"Factoring polynomials with rational coefficients"*, *Math. Ann.* **261**, 515–534 (1982); C. P. Schnorr & M. Euchner (1991); H. Seysen, *Combinatorica* **13**, 363–376 (1993).
* **Core Mathematical Gem:** HNF (`1851`) and SNF (`1861`) produce canonical integer transforms, but often leave highly skewed unimodular bases ($\det U = \pm 1$) with large integer entries. Applying LLL reduction to unimodular periodic/extended integer sublattices yields the shortest, nearly orthogonal unimodular integer basis in polynomial time using exact integer/rational arithmetic.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/integer.rs` and `crates/nyx-analysis/src/circuit/transform.rs` (applied post-HNF/SNF on the periodic sector and extended integer weight matrix $\mathbf{W}$).
* **Why It Beats `scqubits` / Current `nyx`:** Chitta et al. (2022) and `nyx`'s current Stage 2/3 transform use HNF/SNF without lattice basis reduction. Skewed integer weights inflate $\cos(\sum_k w_k \hat\varphi_k)$ bandwidths across charge bases and couple modes unnecessarily. LLL shrinks integer coupling norms and can cut multi-mode Hilbert dimensions by **2×–10× for free** on multi-loop JJ arrays.
* **Tier A / V&V Fit:** **Exact Tier A `0-ULP`** (deterministic integer/`i128` Gram–Schmidt swaps and Lovász checks); invariance of eigenvalues against non-reduced HNF/SNF is an immediate V&V check.
* **PDF Status:** **Not needed** — standard integer-LLL specification is self-contained.

---

### Pillar 2 — Constrained & Symplectic Analytical Mechanics

#### 2. Faddeev–Jackiw Symplectic Reduction & Williamson Normal Form
* **Classic Citation:** J. Williamson, *"On the algebraic problem concerning the normal forms of linear dynamical systems"*, *Am. J. Math.* **58**, 141–163 (1936); P. A. M. Dirac, *Lectures on Quantum Mechanics* (1964 / 1950); L. D. Faddeev & R. Jackiw, *"Hamiltonian reduction of unconstrained and constrained systems"*, *Phys. Rev. Lett.* **60**, 1692–1694 (1988).
* **Core Mathematical Gem:** Rather than forcing singular Lagrangians or flux–charge-mixing elements through second-order Euler–Lagrange inversion and ad-hoc Dirac primary/secondary constraint chains, Faddeev–Jackiw treats the network directly as a first-order Lagrangian $L\,dt = a_j(\xi)\,d\xi_j - H(\xi)\,dt$. Singular zero-modes of the presymplectic 2-form $\omega_{ij} = \partial_i a_j - \partial_j a_i$ systematically eliminate holonomic constraints until $\omega$ is invertible; **Williamson's theorem** then brings any positive-definite quadratic core cleanly into canonical symplectic normal modes via $\mathbf{S}^T \mathbf{M} \mathbf{S} = \operatorname{diag}(\omega_k, \omega_k)$.
* **Exact `nyx` Integration Target:** `crates/nyx-physics/src/circuit.rs` (gyrator / circulator / ideal-transformer branch types staged for `ADR 0149 v1.2`) and `crates/nyx-analysis/src/circuit/{graph.rs,transform.rs}` (unifying `SingularPolicy` and non-reciprocal constraints).
* **Why It Beats `scqubits` / Current `nyx`:** Neither `scqubits` nor standard node-flux quantizers handle arbitrary non-reciprocal gyrator/circulator networks cleanly. Critically, **`nyx-ems` already supports gyrotropic and non-symmetric $3\times 3$ electromagnetic tensors (ADR 136)** — pairing Faddeev–Jackiw + Williamson with `nyx-ems::driven` unlocks the first end-to-end **3D gyrotropic Maxwell FEM → non-reciprocal superconducting circuit quantization** pipeline.
* **Tier A / V&V Fit:** **High Tier A fit** (skew-symmetric real Schur / symplectic reductions are deterministic; analytical gyrator–resonator spectra provide exact V&V closed forms).
* **PDF Status:** **Optional** — standard derivations and algorithms are widely accessible.

---

### Pillar 3 — Classical Multi-Port Network Synthesis & Causality Bounds

#### 3. Brune / Youla / Newcomb / Anderson–Vongpanitlerd Passive Multi-Port Synthesis & Brayton–Moser Mixed Potential
* **Classic Citation:** O. Brune, MIT Thesis (1931); D. C. Youla, *"On the factorization of rational matrices"*, *IRE Trans. Inf. Theory* **IT-7**(3), 172–189 (1961); R. W. Newcomb, *Linear Multiport Synthesis* (McGraw-Hill, 1966); V. Belevitch (1968); B. D. O. Anderson & S. Vongpanitlerd, *Network Analysis and Synthesis: A Modern Systems Theory Approach* (Prentice-Hall, 1973, Positive Real / Kalman–Yakubovich–Popov Lemma); R. K. Brayton & J. K. Moser, *"A theory of nonlinear networks I & II"*, *Q. Appl. Math.* **22**, 1–33 & 81–104 (1964). *(Modern cQED bridge: Solgun, Abraham & DiVincenzo, PRB **90**, 2014; Solgun & DiVincenzo, Ann. Phys. **361**, 605, 2015).*
* **Core Mathematical Gem:** Given any positive-real (passive, causal) multi-port rational impedance/admittance matrix $\mathbf{Y}(s)$ or $\mathbf{Z}(s)$ — including lossy resistors, coupled transformers, and non-reciprocal gyrators — KYP / Youla–Newcomb spectral factorization constructs a **minimal passive state-space realization** $(A, B, C, D)$ realized identically as an equivalent $(C, L, M, T, G, R)$ multi-port circuit, while Brayton–Moser furnishes a unified scalar mixed-potential framework for nonlinear Josephson junctions terminated into that multi-port.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/foster.rs`, `crates/nyx-analysis/src/circuit/fem_bridge.rs`, and `crates/nyx-ems/src/driven.rs` (`ImageProm` → `CircuitRom` → lossy/non-reciprocal Brune–Youla synthesis for `ADR 0149 v1.2`).
* **Why It Beats `scqubits` / Current `nyx`:** Current `foster.rs` synthesizes lossless multi-port Foster networks from real symmetric pole-residue data. Youla–Newcomb–Anderson extends black-box FEM quantization directly to **lossy and non-reciprocal multi-port 3D electromagnetic structures** with exact passivity guarantees before coupling to nonlinear junctions and dressed-state $T_1$/Purcell decay.
* **Tier A / V&V Fit:** **Strong Tier A fit** via deterministic Riccati / skew-symmetric realization routines; certified directly against `DrivenPortData::z_matrix` / `s_matrix` from `nyx-ems`.
* **PDF Status:** **Tier 1 High Value** — **Youla (1961)** and/or **Anderson & Vongpanitlerd (1973), Ch. 5–7** contain the exact para-Hermitian spectral factorization and minimal KYP state-space synthesis edge cases; **Brayton & Moser (1964)** is a helpful **Tier 2** reference for general mixed-potential graph duality.

#### 4. Bode–Fano Broadband Matching Limits & Herglotz–Nevanlinna Sum Rules
* **Classic Citation:** H. W. Bode, *Network Analysis and Feedback Amplifier Design* (1945); R. M. Fano, *"Theoretical limitations on the broadband matching of arbitrary impedances"*, *J. Franklin Inst.* **249**, 57–83 & 139–154 (1950); G. Herglotz (1911); R. Nevanlinna (1922).
* **Core Mathematical Gem:** Any passive lossless matching/filter network connected to a reactive load satisfies strict integral bounds such as $\int_0^\infty \ln(1/|\Gamma(\omega)|)\,d\omega \le \pi/(RC)$, and Herglotz–Nevanlinna integral identities bound total dispersion/reactance sums from low/high-frequency asymptotics.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/report.rs` / `foster.rs` and `crates/nyx-analysis/src/network.rs` as fast zero-solve / post-PROM **physical feasibility certificates** for **Purcell filter passband × stopband suppression** and **JPA / TWPA gain-bandwidth limits**.
* **Why It Beats `scqubits` / Current `nyx`:** Gives circuit/3D-FEM designers instant hard physical bounds *before* launching multi-parameter adjoint or 3D FEM sweeps, immediately flagging unachievable Purcell bandwidth/isolation targets.
* **PDF Status:** **Tier 2 Helpful** — **Fano (1950)** gives the exact multi-pole Chebyshev/Butterworth matching inequalities for coupled-resonator loads.

---

### Pillar 4 — Exact Block-Diagonalization, Normal Forms & Certified Spectral Bounds

#### 5. Kato–Temple Certified Two-Sided Eigenvalue Intervals
* **Classic Citation:** G. Temple, *"The theory of Rayleigh's principle as applied to continuous systems"*, *Proc. R. Soc. A* **119**, 276–293 (1928); T. Kato, *"On the upper and lower bounds of eigenvalues"*, *J. Phys. Soc. Jpn.* **4**, 334–339 (1949) and *Perturbation Theory for Linear Operators* (1966); N. J. Lehmann (1949/1963).
* **Core Mathematical Gem:** Variational Rayleigh–Ritz diagonalization in any truncated Hilbert basis produces **strict upper bounds** $E_n^+$ only. From the residual norm $\|(\hat H - E_n^+)|\psi_n\rangle\|$ (and a rough lower separator $\beta$ for the next level above), **Temple's & Kato's inequalities** produce a rigorous **certified lower bound** $E_n^-$, yielding an exact guaranteed interval $[E_n^-, E_n^+]$ on the true infinite-basis eigenvalue.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/{assemble.rs,kron_op.rs,report.rs}` (computable directly from `KronSumOperator` residual vectors or an enlarged check basis).
* **Why It Beats `scqubits` / Current `nyx`:** This is the exact quantum-spectral analog of `nyx`'s **Prager–Synge (1947)** $H(\mathrm{div})$ capacitance bounds (`ADR 120`): instead of heuristic convergence checks by doubling cutoffs blindly, `circuit_quantize` and `uq_cqed` can emit mathematically certified truncation error bars $[E_n^-, E_n^+]$.
* **PDF Status:** **Tier 1 High Value** — **Kato (1949)** (*J. Phys. Soc. Jpn.* 4, 334–339; optionally Temple 1928) gives the sharp multi-state generalizations beyond ground-state Temple bounds.

#### 6. Cederbaum–Schirmer–Meyer Exact Unitary Multi-Block Diagonalization
* **Classic Citation:** C. Bloch, *Nucl. Phys.* **6**, 329 (1958); P.-O. Löwdin, *J. Math. Phys.* **3**, 969 (1962); J. R. Schrieffer & P. A. Wolff, *Phys. Rev.* **149**, 491 (1966); L. S. Cederbaum, J. Schirmer, and H.-D. Meyer, *"Block diagonalisation of Hermitian matrices"*, *J. Phys. A: Math. Gen.* **22**, 2427–2439 (1989). *(Modern successor: `pymablock`, SciPost 2024).*
* **Core Mathematical Gem:** Proves the unique **least-action** (minimal Frobenius deviation from identity) unitary transformation decoupling a Hermitian Hamiltonian into $M \ge 2$ invariant blocks via block-wise polar decomposition of the eigenvector sub-blocks — cleanly eliminating two-block Schrieffer–Wolff singularities when intruder states cross near avoided crossings.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/effective.rs` (upgrading current single-block Unitary Löwdin extraction to multi-block Cederbaum–Schirmer–Meyer + block invariance diagnostics).
* **Why It Beats `scqubits` / Current `nyx`:** Current `effective.rs` extracts one computational manifold $P$ against $Q$; multi-block CSM handles simultaneous computational + readout + coupler + intruder blocks without losing unitarity or mislabeling states near resonances.
* **PDF Status:** **Tier 1 High Value** — **Cederbaum, Schirmer & Meyer (1989)** (*J. Phys. A* 22, 2427–2439) is exact on the multi-block polar/series uniqueness conditions and phase alignment rules.

#### 7. Birkhoff–Gustavson / Deprit Lie-Transform Canonical Normal Forms
* **Classic Citation:** G. D. Birkhoff (1927); F. G. Gustavson, *Astron. J.* **71**, 670 (1966); A. Deprit, *"Canonical transformations depending on a small parameter"*, *Celest. Mech.* **1**, 12–30 (1969).
* **Core Mathematical Gem:** Recursive Lie-series normal-form transformation $H_{\text{eff}} = \exp(\mathcal{L}_W) H_0$ directly in bosonic creation/annihilation monomials $(\hat a_k, \hat a_k^\dagger)$ without ever forming a tensor-product Hilbert matrix.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/effective.rs` / `ir.rs` (polynomial boson normal-form backend for weakly anharmonic $N = 10$–$100$ mode chips where exact diagonalization hits the exponential wall).
* **Why It Beats `scqubits` / Current `nyx`:** Complements `KronSumOperator` / HD by extracting Kerr, self/cross-Kerr, and Stark shifts analytically on huge multi-resonator processors (and directly bridges to `nyx-analysis::hamiltonian` / BBQ).
* **PDF Status:** **Not needed** — Deprit's recursive Lie triangle identities are standard and completely published.

---

### Pillar 5 — Floquet, Driven Ionization (MIST) & Optimal Quantum Control

#### 8. Shirley–Sambe–Breuer–Holthaus Floquet Formalism + Quantum Chaos Metrics
* **Classic Citation:** J. H. Shirley, *"Solution of the Schrödinger equation with a Hamiltonian periodic in time"*, *Phys. Rev.* **138**, B979–B987 (1965); H. Sambe, *"Steady states and quasienergies of a quantum-mechanical system in an oscillating field"*, *Phys. Rev. A* **7**, 2203–2213 (1973); H.-P. Breuer & M. Holthaus, *"Adiabatic processes in the ionization of highly excited hydrogen atoms"*, *Z. Phys. D* **11**, 1–14 (1989) & *"Quantum phases and Landau–Zener transitions in oscillating fields"*, *Ann. Phys.* **211**, 249–291 (1991); O. Bohigas, M. J. Giannoni, & C. Schmit (1984); W. Magnus (1954).
* **Core Mathematical Gem:** Sambe's extended Hilbert space $(\mathcal{H} \otimes L^2(T))$ reduces periodic driven dynamics $\hat H(t) = \hat H_0 + \hat V \cos(\omega_d t)$ to a static banded block-tridiagonal/Toeplitz Hermitian Floquet Hamiltonian whose time-averaged overlap tracking (Breuer–Holthaus adiabatic Floquet branches) pinpoints exact multi-photon resonances and **measurement-induced state transitions (MIST)** / transmon ionization thresholds, while Magnus expansion handles high-frequency parametric gates and BGS level-spacing ratio $\langle r \rangle$ flags chaotic onset.
* **Exact `nyx` Integration Target:** Planned `ADR 0149 v1.1` module `crates/nyx-analysis/src/circuit/floquet.rs` + `circuit_sweep` drive-amplitude continuation, reusing `KronSumOperator` and `hungarian_rectangular` for Floquet branch tracking.
* **Why It Beats `scqubits` / Current `nyx`:** `scqubits` has no native multi-mode Floquet MIST solver linked to 3D EM geometry; combining 3D FEM drive coupling (`nyx-ems::driven`) with Shirley–Sambe–Breuer–Holthaus predicts readout ionization thresholds directly from chip layout.
* **PDF Status:** **Tier 2 Helpful** — **Breuer & Holthaus (1989 / 1991)** gives the precise quasienergy branch-tracking, Stokes/Landau–Zener tunneling rates, and non-adiabatic ionization criteria at multi-photon crossings. *(Shirley 1965, Sambe 1973, Magnus 1954 need no PDFs.)*

#### 9. Krotov–Tannor Monotonically Convergent Optimal Control & Jurdjevic–Sussmann Controllability
* **Classic Citation:** V. F. Krotov & I. N. Feldman (1983); D. J. Tannor, V. Kazakov, & V. Orlov, in *Time-Dependent Quantum Molecular Dynamics* (1992); A. I. Konnov & V. F. Krotov (1999); V. Jurdjevic & H. J. Sussmann, *J. Differ. Equ.* **12**, 313–329 (1972).
* **Core Mathematical Gem:** Unlike GRAPE (which uses plain gradient ascent plus heuristic line search), Krotov's sequential/overlapping forward–backward update provably yields **monotonic fidelity improvement** at every iteration without step-size tuning, while Lie-algebraic rank tests (Jurdjevic–Sussmann) certify dynamical controllability before optimization starts.
* **Exact `nyx` Integration Target:** Future `circuit_control` module in `nyx-analysis` + `nyx-engine::optimize`, composing natively with `KronSumOperator` propagation (Item #14 below) and chip-geometry adjoints (ADR 142).
* **Why It Beats `scqubits` / Current `nyx`:** Enables **device-to-pulse co-design** inside a single pure-Rust executable (jointly optimizing chip layout + microwave drive pulses).
* **PDF Status:** **Not needed** — Reich, Ndong & Koch (arXiv:1008.5126, 2012) completely documents modern bilinear/nonlinear Krotov updates.

---

### Pillar 6 — Quantum Noise, Open Systems & Instanton Tunneling

#### 10. Yurke–Denker Quantum Network Dissipation, Bloch–Redfield & Gardiner–Collett Input-Output
* **Classic Citation:** R. Kubo (1957); A. G. Redfield, *IBM J. Res. Dev.* **1**, 19–31 (1957); S. Nakajima (1958) & R. Zwanzig (1960); A. O. Caldeira & A. J. Leggett, *Ann. Phys.* **149**, 374–456 (1983); B. Yurke & J. S. Denker, *"Quantum network theory"*, *Phys. Rev. A* **29**, 1419–1437 (1984); C. W. Gardiner & M. J. Collett, *Phys. Rev. A* **31**, 3761 (1985); G. Lindblad (1976).
* **Core Mathematical Gem:** Yurke & Denker rigorously derive canonical Heisenberg–Langevin equations and bath spectral densities directly for nonlinear Josephson circuits wired to semi-infinite lossy causal transmission-line networks (showing exact port-impedance coupling operators beyond phenomenological models). Combining this with Bloch–Redfield / unified secularized GKSL master equations and Gardiner–Collett input-output yields full open-system readout spectra $S_{21}(\omega)$, Purcell-filter leakage dynamics, correlated decay, and non-Gaussian TLS/telegraph dephasing.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/noise.rs` (upgrading static FGR $T_1/T_\phi$ to dynamical dressed Bloch–Redfield / input-output readout spectra fed by `CircuitRom` and Brune/Youla port impedances).
* **Why It Beats `scqubits` / Current `nyx`:** Directly closes the loop from **3D Maxwell FEM port scattering $\mathbf{Y}(\omega)$ (`nyx-ems::driven`) → passive circuit synthesis → dynamical open-quantum-system gate/readout infidelity**.
* **PDF Status:** **Tier 1 High Value** — **Yurke & Denker (1984)** (*PRA* 29, 1419–1437) is essential for canonical impedance-to-Langevin bath operator signs and multi-port resistive constraints.

#### 11. Kramers–Langer–Callan–Coleman Instanton Tunneling & Phase-Slip Rates
* **Classic Citation:** H. A. Kramers, *Physica* **7**, 284 (1940); J. S. Langer, *Ann. Phys.* **54**, 258 (1969); C. G. Callan & S. Coleman, *"Fate of the false vacuum. II. First quantum corrections"*, *Phys. Rev. D* **16**, 1762 (1977); A. J. Leggett et al., *Rev. Mod. Phys.* **59**, 1 (1987).
* **Core Mathematical Gem:** Semi-classical Euclidean instanton ("bounce") + 1-loop fluctuation determinant calculates exponentially small tunnel splittings ($\Delta E / E_J \sim e^{-S_E/\hbar} \ll 10^{-14}$) and thermal/quantum phase-slip escape rates in multi-well Josephson potentials cleanly, far below the `f64` machine-epsilon cancellation floor of numerical eigensolvers.
* **Exact `nyx` Integration Target:** `crates/nyx-analysis/src/circuit/effective.rs` / `noise.rs` for protected $0$-$\pi$ qubits, heavy fluxoniums, and multi-junction superinductor chains.
* **Why It Beats `scqubits` / Current `nyx`:** Direct diagonalization hits `f64` catastrophic cancellation whenever protected tunnel splittings drop below $\sim 10^{-14}\,\text{GHz}$ (roughly $< 0.1\,\text{Hz}$ on a $10\,\text{GHz}$ scale). Instanton calculus stays accurate across orders of magnitude where `eig` only sees floating-point noise.
* **PDF Status:** **Not needed** — standard bounce/WKB/instanton formulas are open and well documented.

---

### Pillar 7 — Quantum Information Bases, DVR, Tensor Trees & Propagators

#### 12. Zak / Modular Coordinate Basis for Bosonic GKP & Protected Qubits
* **Classic Citation:** J. Zak, *"Finite translations in solid-state physics"*, *Phys. Rev. Lett.* **19**, 1385–1387 (1967); Y. Aharonov, H. Pendleton, & A. Petersen, *Int. J. Theor. Phys.* **2**, 213 (1969); D. Gottesman, A. Kitaev, & J. Preskill, *"Encoding a qubit in an oscillator"*, *Phys. Rev. A* **64**, 012310 (2001).
* **Core Mathematical Gem:** The **Zak transform** maps continuous 1D phase/flux wavefunctions $\psi(\varphi)$ on $\mathbb{R}$ onto a compact bivariate torus $(\varphi \bmod 2\pi m,\; q \bmod \dots)$ that simultaneously diagonalizes lattice displacement operators $\hat T_a, \hat T_b$ and factors an infinite-dimensional bosonic/circuit mode cleanly into a **logical subsystem × gauge subsystem** (Subsystem Decomposition).
* **Exact `nyx` Integration Target:** `ExtendedBasis::ZakModular` inside `crates/nyx-analysis/src/circuit/basis.rs` and `crates/nyx-physics/src/circuit.rs`.
* **Why It Beats `scqubits` / Current `nyx`:** Neither `scqubits` nor `SQcircuit` provides a built-in Zak/modular basis. It dramatically accelerates simulation of periodic high-impedance / $0$-$\pi$ / GKP-encoding circuits and exposes logical error rates directly.
* **PDF Status:** **Not needed** — Zak (1967) and GKP / Grimsmo–Puri Zak-SSD derivations (arXiv:2106.12989) are openly available.

#### 13. Makhlin Local Invariants & Cartan KAK Weyl Chamber Geometry
* **Classic Citation:** Yu. Makhlin, *"Nonlocal properties of two-qubit gates and mixed states, and the optimization of quantum computations"*, *Quantum Inf. Process.* **1**, 243–252 (2002; arXiv:quant-ph/0002045); J. Zhang, J. Vala, S. Sastry, & K. B. Whaley, *PRA* **67**, 042313 (2003).
* **Core Mathematical Gem:** Every two-qubit unitary $U \in \mathrm{SU}(4)$ decomposes via Cartan KAK $U = (k_1 \otimes k_2)\exp\!\big(i\sum_{\alpha=x,y,z} c_\alpha \sigma_\alpha\otimes\sigma_\alpha\big)(k_3 \otimes k_4)$, where three analytical **Makhlin local invariants** $(G_1, G_2, G_3)$ uniquely map $U$ to its canonical Weyl-chamber coordinates $(c_1, c_2, c_3)$ — telling you immediately whether a chip's coupler interaction can synthesize `CZ`, `CNOT`, `iSWAP`, or any perfect entangler in minimum time.
* **Exact `nyx` Integration Target:** Lightweight post-processor in `crates/nyx-analysis/src/circuit/effective.rs` & `report.rs` (acting directly on 2-qubit `EffectiveHamiltonian` blocks or time-propagated $4\times 4$ gate unitaries).
* **Why It Beats `scqubits` / Current `nyx`:** Connects 3D chip FEM geometry + tunable coupler sweep **directly to quantum-information Weyl chamber trajectories and minimum-time two-qubit gate feasibility** in ~150 lines of deterministic closed-form Rust.
* **PDF Status:** **Not needed** — arXiv:quant-ph/0002045 and Zhang–Vala–Sastry–Whaley (arXiv:quant-ph/0209120) are open on arXiv.

#### 14. PO-DVR, Tal-Ezer–Kosloff Chebyshev Propagator, Jacobi–Davidson & MCTDH
* **Classic Citation:** J. C. Light, I. P. Hamilton, & J. V. Lill (1985); J. Echave & D. C. Clary, *"Potential optimized discrete variable representation"*, *Chem. Phys. Lett.* **190**, 225–230 (1992); D. T. Colbert & W. H. Miller (1992); H. Tal-Ezer & R. Kosloff, *"An accurate and efficient scheme for propagating the time dependent Schrödinger equation"*, *J. Chem. Phys.* **81**, 3967–3971 (1984); G. L. G. Sleijpen & H. A. van der Vorst, *SIAM J. Matrix Anal. Appl.* **17**, 401 (1996); H.-D. Meyer, U. Manthe, & L. S. Cederbaum, *Chem. Phys. Lett.* **165**, 73 (1990) & M. H. Beck et al., *Phys. Rep.* **324**, 1 (2000) (MCTDH).
* **Core Mathematical Gems & `nyx` Targets:**
  * **PO-DVR (`basis.rs`):** Contract a large 1D `SincDvr` reference grid into $M \ll N_{\text{DVR}}$ eigenstates of the 1D potential slice, then diagonalize $\hat\varphi$ on that subspace to create localized quadrature points tailored to double-well / periodic Josephson barriers — cutting basis sizes **3×–5×** per extended mode with spectral accuracy.
  * **Jacobi–Davidson (`femcore::linalg::jd` + `kron_op.rs`):** `femcore::linalg::jd::jacobi_davidson` is **already implemented in `nyx` for complex operators (`C64`)**, matching `KronSumOperator` (`LinearOperator<C64>`), yet unused by `circuit`! Wiring preconditioned JD for interior / target-shift eigenpairs over `KronSumOperator` breaks the ground-state-shift bottleneck of `lobpcg` when probing excited readout/coupler states. (Similarly, `femcore::linalg::expm::expv` provides an already-ported matrix-free Krylov exponential alongside `expm`.)
  * **Tal-Ezer–Kosloff Chebyshev Propagator (`kron_op.rs` / `effective.rs`):** Expands $e^{-i\hat H t}|\psi\rangle = \sum_k a_k(t) T_k(\hat H_{\text{scaled}})|\psi\rangle$ using Bessel weights $J_k(\Delta E\,t / \hbar)$ and matrix-free `KronSumOperator` matvecs — zero time-step discretization error, machine-precision unitarity, ideal for two-qubit gate unitaries and Floquet monodromy operators.
  * **MCTDH / ML-MCTDH (`hd.rs`):** Generalizes static `SubsystemTree` HD to variationally optimized, variationally adaptive tensor trees for **10–30+ strongly coupled modes** (large chains, metamaterials).
* **PDF Status:** **Tier 2 Helpful** for **Echave & Clary (1992)** (exact PO-DVR grid symmetrization & kinetic-matrix contraction details); **not needed** for Tal-Ezer–Kosloff, Colbert–Miller, JD (already in repo), or MCTDH (Beck et al. 2000 review is open).

---

## 3. Scored Leverage vs. Complexity Matrix & Phased Execution Roadmap

| # | Classic Method | Era | Target Module(s) | Leverage | Effort | Tier A `0-ULP` Fit | Wave | PDF Needed? |
| :---: | :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| 1 | **LLL Lattice Reduction** | 1982 | `circuit/{integer,transform}.rs` | **Very High** | Low | Exact (`i128`) | **Wave A** | No |
| 2 | **PO-DVR** | 1992 | `circuit/basis.rs`, `physics/circuit.rs` | **High** | Low | Exact (`Par::Seq`) | **Wave A** | Tier 2 |
| 3 | **Kato–Temple Spectral Bounds** | 1928/49 | `circuit/{assemble,kron_op,report}.rs` | **High** | Low–Med | Exact (`0-ULP`) | **Wave A** | **Tier 1** |
| 4 | **Cederbaum–Schirmer–Meyer Multi-Block** | 1989 | `circuit/effective.rs` | **High** | Low–Med | Exact (`Par::Seq`) | **Wave A** | **Tier 1** |
| 5 | **Makhlin + Cartan KAK / Weyl** | 2002 | `circuit/{effective,report}.rs` | **Med–High** | Low | Exact closed-form | **Wave A** | No |
| 6 | **Wire `femcore::linalg::jd`** | 1996 | `circuit/{assemble,kron_op}.rs` | **High** | Low | Already in `femcore` | **Wave A** | No |
| 7 | **Shirley–Sambe–Breuer–Holthaus Floquet** | 1965–91 | `circuit/floquet.rs` (`ADR 0149 v1.1`) | **Very High** | Medium | Exact (`hungarian`) | **Wave B** | Tier 2 |
| 8 | **Faddeev–Jackiw + Williamson** | 1936/88 | `physics/circuit.rs`, `circuit/transform.rs` (`v1.2`) | **Very High** | Med–High | Deterministic | **Wave B** | No |
| 9 | **Youla / Newcomb / KYP (+ Brayton–Moser)** | 1961–73 | `circuit/{foster,fem_bridge}.rs`, `ems/driven` (`v1.2`) | **Very High** | High | Deterministic | **Wave B** | **Tier 1** (+T2) |
| 10 | **Bode–Fano & Herglotz Bounds** | 1950 | `circuit/{foster,report}.rs`, `network.rs` | **Medium** | Low | Closed-form | **Wave B** | Tier 2 |
| 11 | **Tal-Ezer–Kosloff + Krotov QOC** | 1983–92 | `circuit/{kron_op,control}.rs` | **High** | Medium | Exact (`Bessel`/`Cheb`) | **Wave C** | No |
| 12 | **Yurke–Denker + Bloch–Redfield + IO** | 1957–85 | `circuit/noise.rs`, `circuit_inspect` | **Very High** | Med–High | Deterministic | **Wave C** | **Tier 1** |
| 13 | **Zak / GKP Modular Basis** | 1967/01 | `circuit/basis.rs`, `physics/circuit.rs` | **High** | Medium | Deterministic | **Wave C** | No |
| 14 | **Callan–Coleman Instantons & ML-MCTDH** | 1977/90 | `circuit/{effective,hd}.rs` | **Med–High** | High | Deterministic | **Wave C** | No |
| 15 | **Birkhoff–Gustavson / Deprit Normal Forms** | 1969 | `circuit/{ir,effective}.rs` | **High** | Med–High | Pure algebraic | **Wave C** | No |

### Wave Breakdown

* **Wave A — High-ROI Quick Wins (No Architecture Churn, Most Need Zero PDFs):**
  Immediate 2×–10× basis shrinkage (**LLL**, **PO-DVR**), interior targeting (**wire `femcore::linalg::jd`**), two-qubit gate metrics (**Makhlin/Weyl**), plus certified two-sided spectral error bars (**Kato–Temple**) and multi-subspace singularity-free effective Hamiltonians (**Cederbaum–Schirmer–Meyer**).
* **Wave B — `ADR 0149 v1.1` & `v1.2` Core Engines:**
  Driven **Floquet / MIST ionization** (`v1.1`), **Faddeev–Jackiw + Williamson** canonical quantization of non-reciprocal gyrators/circulators + **Youla–Newcomb–Anderson KYP** synthesis directly off `nyx-ems` (including `ADR 136` gyrotropic 3D FEM!), plus **Bode–Fano** Purcell/JPA design bounds (`v1.2`).
* **Wave C — Dynamics, Open Systems & Bosonic/Protected QEC:**
  Matrix-free **Chebyshev time propagation** + **Krotov** pulse control + **Yurke–Denker / Bloch–Redfield** open-system readout/dynamics + **Zak/GKP** modular bases, **instanton** tunnel splittings, **Deprit** Lie normal forms, and **ML-MCTDH** for 10–30+ mode chips.

---

## 4. Targeted PDF Wish-List (Only 7 Paywalled Pre-1995 Papers)

**Do NOT send PDFs upfront for most of these.** Roughly two-thirds of the algorithms above are completely self-contained or freely available on arXiv/open archives (LLL, Williamson, Faddeev–Jackiw, Shirley, Sambe, Magnus, Zak, Tal-Ezer–Kosloff, Makhlin, GKP, Callan–Coleman, Krotov, Deprit, Jacobi–Davidson).

Only these **7 primary pre-1995 papers** carry subtle proofs, sign conventions, or algorithmic edge cases where having the original PDF genuinely improves implementation fidelity:

### Tier 1 — High Value Before Coding Their Modules (4 PDFs)
1. **Cederbaum, L. S., Schirmer, J., & Meyer, H.-D. (1989).** *"Block diagonalisation of Hermitian matrices"*, *J. Phys. A: Math. Gen.* **22**, 2427–2439. *(Exact multi-block least-action unitary uniqueness & phase alignment for `effective.rs`.)*
2. **Youla, D. C. (1961).** *"On the factorization of rational matrices"*, *IRE Trans. Inf. Theory* **IT-7**(3), 172–189 — **or** **Anderson, B. D. O., & Vongpanitlerd, S. (1973).** *Network Analysis and Synthesis* (Prentice-Hall), Ch. 5–7 (KYP Positive Real Lemma & minimal multi-port synthesis for `foster.rs` / `fem_bridge.rs`).
3. **Yurke, B., & Denker, J. S. (1984).** *"Quantum network theory"*, *Phys. Rev. A* **29**, 1419–1437. *(Canonical circuit dissipation, causality signs, & impedance-coupled Langevin operators for `noise.rs`.)*
4. **Kato, T. (1949).** *"On the upper and lower bounds of eigenvalues"*, *J. Phys. Soc. Jpn.* **4**, 334–339 *(optionally paired with G. Temple, Proc. R. Soc. A **119**, 276–293, 1928)*. *(Exact residual lower-bound formulas across excited manifolds for `assemble.rs` / `report.rs`.)*

### Tier 2 — Helpful When Starting Wave A/B Sub-Modules (3 PDFs)
5. **Breuer, H.-P., & Holthaus, M. (1989 / 1991).** *"Adiabatic processes in the ionization of highly excited hydrogen atoms"*, *Z. Phys. D* **11**, 1–14 (1989) **or** *Ann. Phys.* **211**, 249–291 (1991). *(Instantaneous Floquet state tracking & MIST resonance crossing criteria.)*
6. **Echave, J., & Clary, D. C. (1992).** *"Potential optimized discrete variable representation"*, *Chem. Phys. Lett.* **190**, 225–230. *(PO-DVR contraction & kinetic-matrix transformation rules.)*
7. **Fano, R. M. (1950).** *"Theoretical limitations on the broadband matching of arbitrary impedances"*, *J. Franklin Inst.* **249**, 57–83 & 139–154 *(optionally **Brayton & Moser (1964)**, Q. Appl. Math. **22**, 1 & 81)*. *(Exact coupled-resonator matching integral inequalities for Purcell/JPA ceilings.)*
