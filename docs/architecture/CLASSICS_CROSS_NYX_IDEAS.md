# Cross-`nyx` Classics & Unwired-Solver Spillover Catalog

> **Purpose:** Hand-off catalog for future sessions covering classic mathematical, numerical, and physical breakthroughs discovered outside cQED / superconducting circuit quantization, mapped directly to `nyx`'s non-cQED solvers (`nyx-ems`, `nyx-sms`, `nyx-dfs`, `nyx-analysis`, `nyx-engine`, `geom`, `femcore`) and open rough spots.  
> **Companion cQED report:** [CLASSICS_CQED_RESEARCH.md](CLASSICS_CQED_RESEARCH.md)

---

## Priority Triage Table (Top Cross-`nyx` Wins)

| Priority | Domain | Classic Idea / Existing Asset | Direct Payoff in `nyx` |
| :---: | :--- | :--- | :--- |
| **1** | **Unwired `femcore::linalg` Solvers** | `nleigs`*, `contour`, `chebfsi`*, `lowrank`, `gcrodr`*, `schwarz`*, `ads`*, `ts`*, `matfree`, `expm::expv` | Immediate activation of already-ported Rust solvers across dispersive EM, BEM, Floquet `R31`, sweeps, and transient heat/SMS (`*` = gated under `#[cfg(feature = "extra-solvers")]`). |
| **2** | **FDTD / DGTD Adjoints & High-$Q$** | Revolve checkpointing (2000), DFT adjoints (2004), Mandelshtam–Taylor FDM (1997) | Unlocks `Study::Fdtd`/`Study::Dgtd` broadband inverse design (currently `Unsupported`) and cuts high-$Q$ TD ringdown cost dramatically. |
| **3** | **Fast Integral Equations (`nyx-dfs`)** | FMM / ACA / $\mathcal{H}^2$-matrices (1987–2000) via unwired `femcore::linalg::lowrank` | Eliminates $O(N^3)$ dense scaling in `planar_bem` and `magneto::planar_stream`, scaling to $10^5$–$10^6$ panels. |
| **4** | **Goal-Oriented DWR AMR & `R6f`/`R31`** | Becker–Rannacher DWR (2001) reusing ADR 142 adjoints + Braess–Schöberl fluxes | Fixes `nyx-sms` anchor-loss stress singularities (`R6f`) and drives goal-oriented AMR for $Q$-factor, $S_{21}$, and optomechanical $g_0$. |
| **5** | **Data-Driven Passive MOR & UQ** | Loewner (1934/2007), Vector Fitting (1999), AAA (2018), Wiener/Xiu–Karniadakis PCE | Broadband passive multi-port SPICE/Verilog-A macromodeling across EME/FDTD/DGTD/piezo and surrogate UQ beyond cQED. |

---

## 1. Immediate Unwired Solver Goldmine Inside `crates/femcore/src/linalg/`

An audit of [crates/femcore/src/linalg/mod.rs](../../crates/femcore/src/linalg/mod.rs) and all workspace physics crates shows several classical solver modules **already ported and tested in `femcore::linalg`**, yet having **zero (or minimal) production callers** in `nyx-{ems,sms,dfs,engine}` (note: modules marked `[extra-solvers]` require enabling `#[cfg(feature = "extra-solvers")]`):

| Already-Ported Module | Feature Gate | Classic Algorithm | Current Caller Status | High-ROI Cross-`nyx` Wiring Target |
| :--- | :--- | :--- | :--- | :--- |
| `femcore::linalg::nleigs` | `extra-solvers` | Rational Krylov NEP (Güttel et al. 2014) | Unwired in production | True nonlinear dispersive eigenproblems $T(\omega)x = 0$ (Drude/Lorentz/Sellmeier QNMs) in `nyx-ems::{cavity,bloch}`. |
| `femcore::linalg::contour` & `nep::beyn_contour` | always-on | Polizzi FEAST / Sakurai–Sugiura / Beyn contour eigensolvers | `nep` used only for derivatives in `ems::sensitivity`; `contour` unwired | Embarrassingly parallel interior/multi-shift band diagrams (`FR-OMC-3`) and lossy dispersive plasmonic/PML eigenmodes. |
| `femcore::linalg::chebfsi` | `extra-solvers` | Zhou–Saad Chebyshev-filtered subspace iteration ($B = I$ standard Hermitian) | Unwired in production | Clustered interior Hermitian band solves (requires $B$-Cholesky/pre-reduction if $B \neq I$). |
| `femcore::linalg::lowrank` | `aca_full` always-on; `aca_partial`/`Hodlr`/`HodlrLu` `extra-solvers` | Bebendorf ACA (2000) / HODLR hierarchical matrices | Unwired in production | Compressing dense $O(N^3)$ `nyx-dfs::planar_bem` and `nyx-dfs::magneto::planar_stream` operators (currently weak-admissibility only). |
| `femcore::linalg::ksp::gcrodr` | `extra-solvers` | Parks et al. (2006) Krylov subspace recycling | Unwired in production | Multi-frequency `nyx-ems::driven`, multi-angle scattering, and Bloch $k$-path iterative sweeps. |
| `femcore::linalg::schwarz` | `extra-solvers` | 1-/2-level RAS / ASM DD (Nicolaides coarse space) | Unwired in production | Scalable domain-decomposition preconditioning for `R31` (large 3D complex Floquet pencils where LU OOMs). |
| `femcore::linalg::ads` | `extra-solvers` | Hiptmair–Xu / Kolev–Vassilevski $H(\mathrm{div})$ auxiliary-space PC | Unwired in production | Lowest-order $H(\mathrm{div})$ Raviart–Thomas flux reconstruction (`femcore::rt`) and $H(\mathrm{div})$ systems. |
| `femcore::linalg::ts::{bdf,newmark,rosenbrock}` | `extra-solvers` | Adaptive BDF (linear $My'+Ky=f$), Newmark-$\beta$, ROS2 | `newmark` & `rosenbrock` unused in physics; `heat.rs` uses fixed `bdf2_substeps = 8` | Adaptive-step nonlinear transient thermal pulses in `nyx-dfs::heat` and transient elastodynamics in `nyx-sms`. |
| `femcore::linalg::expm::expv` | always-on | Sidje EXPOKIT matrix-free Krylov $\exp(A)v$ | `expm` used in `basis.rs`/`hamiltonian.rs`; `expv` unused in physics | Large-system time evolution and exponential integrators without dense matrix assembly. |
| `femcore::linalg::matfree` | always-on | Orszag (1980) sum-factorized spectral elements | Only `Gll` quadrature tables used in `dgtd.rs` | Partial-assembly / matrix-free $p \ge 3$ high-order 3D FEM on CPU and `wgpu` (`ADR 146`). |

*(Other already-present `[extra-solvers]` modules with zero production callers include `minres`, `bicgstab`, `cocr`, `idrs`, `qmr`, `bsr`, and `mixed::MixedPrecisionLu`.)*

---

## 2. Domain-by-Domain Classic Math & Physics Gems (Outside cQED)

### A. Frequency-Domain Photonics & Electromagnetics (`nyx-ems`, `nyx-analysis::{farfield,beam}`)
* **Wigner–Smith Time-Delay Matrix & Herglotz–Nevanlinna Sum Rules** (E. P. Wigner, *Phys. Rev.* **98**, 145, 1955; F. T. Smith, *Phys. Rev.* **118**, 349, 1960; R. Nevanlinna, 1922): Forms $\mathbf{Q} = -j \mathbf{S}^\dagger (d\mathbf{S}/d\omega)$ directly from `nyx-ems::{driven,eme}` to identify slow-light / principal dwell-time modes, optical micro-manipulation forces, and passive causal dispersion bounds.
* **High-Wavenumber ($kL \gg 1$) Indefinite Helmholtz/Maxwell Preconditioning** (Y. A. Erlangga, C. Vuik, & C. W. Oosterlee 2004 Complex Shifted Laplacian + deflation; M. J. Gander 2006 Optimized Schwarz; B. Engquist & L. Ying 2011 Sweeping preconditioners; C. Farhat / A. Toselli FETI-DP / BDDC): Directly addresses `AmsP2` degradation on electrically large 3D photonic domains and `R31` sparse-LU OOMs on large 3D Floquet photonic/phononic crystals.
* **Layered-Media / Stratified NFFFT via Sommerfeld Integrals & DCIM** (A. Sommerfeld 1909; D. G. Fang, J. J. Yang, & K. K. Kong 1988; M. I. Aksun 1996; J.-P. Yang, J.-P. Hugonin, & P. Lalanne reciprocity NFFFT): Upgrades `nyx-analysis/src/farfield.rs` beyond homogeneous Stratton–Chu / single-interface Fresnel to exact wafer/multilayer-stack radiation patterns for metasurfaces, LEDs, and on-chip antennas.
* **Quasinormal Mode (QNM) Normalization & Dispersive NEP** (P. Lalanne, C. Sauvan, J. P. Hugonin; T. Weiss; P. T. Kristensen): Paired with `femcore::linalg::{nleigs,contour,nep}` so `nyx-ems::{cavity,bloch}` solve true dispersive Drude/Lorentz/Sellmeier nonlinear eigenproblems with exact PML-normalized modal volumes $V_{\text{eff}}$ and Purcell factors.
* **Schwinger Variational Principle (1947) & Rumsey Reaction Concept (1954)**: Stationary second-order functionals for waveguide discontinuity reactances and scattering overlaps without full-domain re-solves.
* **Higher-Order ($p \ge 3$) $hp$-FEM Curl-Conforming Bases** (J.-C. Nédélec 1980; A. Bossavit 1988; L. Demkowicz; S. Zaglmayr & J. Schöberl): Breaks current $P_2$ cap in `nyx-ems` for dramatically lower numerical phase dispersion in optical resonators and waveguides.

### B. Eigenmode Expansion & Gratings (`nyx-ems::eme`)
* **Gelfand–Levitan–Marchenko (1951–1955) & Bruckstein–Levy–Kailath (1985) Inverse Scattering / Layer Peeling:** A. M. Bruckstein, B. C. Levy, & T. Kailath, *"Differential methods in inverse scattering"*, *SIAM J. Appl. Math.* **45**, 312–335 (1985). Maps a target complex reflection/dispersion spectrum $R(\omega)$ analytically onto the spatial coupling profile $\kappa(y)$ for direct **Bragg grating, apodized filter, and corrugated waveguide synthesis** without expensive trial-and-error sweeps.
* **Smooth Taper & Grating Methods without Staircasing:** Chandezon C-method (1980) curvilinear coordinates, Moharam–Gaylord RCWA (1981) with **Lifeng Li's Fourier Factorization Rules (1996)**, Granet Adaptive Spatial Resolution (1999), and Bienstman–Baets CAMFR PML-EME biorthogonality regularization + Sammut–Snyder radiation continuum modeling.

### C. Time-Domain Electromagnetics (`nyx-ems::{fdtd,dgtd}`)
* **Mandelshtam–Taylor Filter Diagonalization Method (FDM)** (V. A. Mandelshtam & H. S. Taylor, *J. Chem. Phys.* **107**, 6756, 1997 — basis of `harminv`): Replaces basic Prony/Matrix-Pencil in `fdtd` (`find_resonances_prony`) to resolve closely spaced high-$Q$ modes cleanly from much shorter time-domain ringdowns.
* **Breaking Explicit CFL Stalls in Multiscale Structures:** ADI-FDTD / LOD-FDTD (Namiki 1999; Zheng–Chen–Zhang 1999), IMEX-DGTD (Dolean–Fezoui–Lanteri), and **Hochbruck–Ostermann exponential/Krylov integrators** (reusing `femcore::linalg::expm`) for thin 2D sheets, graphene, or subwavelength plasmonic gaps where explicit LTS stalls.
* **Hyperbolic Divergence Cleaning & Entropy-Stable DG:** Munz–Omnes–Schneider (2000) GLM-Maxwell divergence cleaning and Hesthaven–Warburton / Chan energy-stable SBP-SAT curvilinear DG operators for long-time stability on curved nonlinear cells.
* **Time-Domain Adjoint Sensitivities (`Study::Fdtd` & `Study::Dgtd`, currently `Unsupported`):** **Griewank–Walther Revolve binomial checkpointing (2000)** for general dispersive/nonlinear TD adjoints and **frequency-domain DFT adjoints** (Nikolova 2004 / Lalau-Keraly / Hughes et al.) for linear broadband inverse photonics with $O(1)$ spatial memory in frequency slices.
* **Broadband Oblique Bloch FDTD:** Split-field / Constant-$k_x$ / Sine–Cosine transformed-field FDTD (Roden–Gedney, Harms–Mittra).

### D. Nonlinear Optics (`nyx-ems::nonlinear`)
* **Lugiato–Lefever Equation (LLE, 1987), Ikeda Map & Split-Step / AFT Harmonic Balance:** Cameron & Giffin (1989) alternating frequency–time (AFT) Harmonic Balance and **Deprit (1969)** Lie normal forms generalize current 1–3 tone 3D FEM (`nonlinear.rs`) to **hundreds of coupled Kerr frequency-comb lines** seeded by FEM dispersion $\beta(\omega)$ and $\gamma$.
* **Numerical Bifurcation Detection & Deflated Continuation:** Doedel (AUTO) / Kuznetsov / Seydel Hopf/pitchfork bifurcation and modulation-instability detection along Keller pseudo-arclength curves + Farrell–Birkisson–Funke deflated continuation + **missing Wirtinger-transpose adjoints** for `NonlinearDriven` and `NonlinearModes` in `nyx-ems/src/sensitivity.rs`.

### E. Solid Mechanics, MEMS, Piezoelectrics & Elastodynamics (`nyx-sms`, `nyx-analysis::piezo_resonator`)
* **Classic Piezoelectric & Acoustic Perturbation Theorems:** R. D. Mindlin (1951), H. F. Tiersten (*Linear Piezoelectric Plate Vibrations*, 1969), and B. A. Auld (*Acoustic Fields and Waves in Solids*, 1973). Exact closed-form variational/reciprocity perturbation formulas for mass-loading sensors, initial bias stresses, and temperature drift from one reference eigenmode.
* **Thermoelastic Damping (TED) for MEMS $Q$:** C. Zener (*Phys. Rev.* **52**, 230, 1937) & R. Lifshitz & M. L. Roukes (*PRB* **61**, 5600, 2000) coupled $(u, T)$ non-symmetric eigenproblem, complementing current Kelvin–Voigt viscosity (`eta`) and Akhiezer loss for crystalline MEMS resonators.
* **Block Saddle-Point Preconditioning for Coupled Piezo `(u, phi)`:** H. Elman, D. Silvester, & A. Wathen / M. Benzi, G. H. Golub, & J. Liesen Schur-complement block preconditioners combining `amg_elastic` on $K_{uu}$ and scalar `Amg` on $S_\phi = K_{\phi\phi} + K_{u\phi}^T \tilde K_{uu}^{-1} K_{u\phi}$, scaling 3D BAW/FBAR/SAW solves to millions of DOFs beyond direct solvers.
* **Prestressed Modal Analysis & Locking-Free Thin-MEMS Elements:** Total/Updated Lagrangian finite-strain FEM (K.-J. Bathe; T. Belytschko–Liu–Moran) + stress-stiffened modes $(K + K_\sigma(\sigma_0))\phi = \omega^2 M\phi$ (essential for tensioned SiN nanomechanical dissipation dilution!) + B-bar/F-bar mixed $u$-$p$ (T. J. R. Hughes) and MITC shell elements (Bathe–Dvorkin) + electromechanical pull-in (Senturia / Aluru).
* **Anisotropic Elastic PML Stability & Continued-Fraction ABCs:** E. Bécache, S. Fauqueux, & P. Joly (2003) slowness-surface stability criterion + M. N. Guddati & K. W. Lim (2006) Perfectly Matched Discrete Layers (PMDL) for grazing waves, plus missing **piezoelectric / `Study::Driven` sensitivities** in `nyx-sms/src/sensitivity.rs`.

### F. Thermal, Conduction, Electrostatics, Magnetostatics & Fast BEM (`nyx-dfs`)
* **Fast BEM & Stream-Function Compression ($O(N^3) \to O(N \log N)$):** L. Greengard & V. Rokhlin FMM (1987), K. Nabors & J. White FastCap (1991), J. R. Phillips & J. K. White pFFT (1997), and W. Hackbusch / M. Bebendorf ACA & $\mathcal{H}^2$-matrices (2000) — immediately eliminating cubic dense `dense_eigh` / dense Biot–Savart bottlenecks in `planar_bem.rs` and `magneto.rs::planar_stream`.
* **Surface-to-Surface Radiative View Factors & Radiosity:** R. Siegel & J. R. Howell / M. F. Cohen & D. P. Greenberg hemicube radiosity (1985) for multi-surface vacuum MEMS, cryostat shielding, and photonic thermal radiation beyond single-$T_{\text{amb}}$ radiation.
* **Magneto-Quasi-Static Eddy Currents ($A$–$\phi$ / $T$–$\Omega$) & Nonlinear $B$–$H$:** O. Bíró & K. Preis (1989) gauged $A$–$\phi$ / $T$–$\Omega$ eddy-current formulations + Newton $B(H)$ saturation + missing `conduction` and `heat_transient` adjoints in `nyx-dfs/src/sensitivity.rs`.

### G. Multiphysics, ROM/MOR & General-Physics UQ (`femcore::transfer`, `femcore::linalg::prom`, `nyx-engine`, `nyx-analysis`)
* **Data-Driven Passive Macromodeling Beyond `ImageProm`:** **Loewner Matrix Framework** (C. Loewner 1934; A. J. Mayo & A. C. Antoulas 2007), **Vector Fitting** (B. Gustavsen & A. Semlyen 1999), **AAA Rational Approximation** (Nakatsukasa–Sète–Trefethen 2018), **PRIMA** (Odabasioglu–Celik–Pileggi 1998), and **IRKA $\mathcal{H}_2$-optimal MOR** (Gugercin–Antoulas–Beattie 2008) + Hamiltonian/LMI passivity enforcement (Grivet-Talocia & Gustavsen) — producing passive SPICE/Verilog-A models across EME, FDTD, DGTD, and piezo.
* **Parametric & Nonlinear MOR:** **Reduced Basis Method (RBM)** with greedy *a posteriori* error bounds (Rozza–Huynh–Patera 2008) and **POD + DEIM / Q-DEIM** (Chaturantabut–Sorensen 2010; Drmač–Gugercin 2016) to parameterize geometry/material changes (not only frequency $\omega$).
* **General-Physics Surrogate UQ:** N. Wiener (1938) / D. Xiu & G. E. Karniadakis (2002) **Polynomial Chaos Expansions (PCE)**, S. Smolyak (1963) sparse grids (Nobile–Tempone–Webster 2008), Sobol global sensitivity indices, and Kriging/EGO surrogates extending `uq.rs` and `qmc.rs` to photonics, MEMS, and thermal design.
* **Strong Partitioned Multiphysics & Exact Conservative Transfer:** **IQN-ILS** (J. Degroote, K.-J. Bathe, & J. Vierendeels 2009) / JFNK (Knoll–Keyes 2004) upgrading Anderson (`m=5`) in `nyx-engine/src/solve.rs` near bistability/runaway; **Farrell–Maddison (2011) conservative supermesh projection** + **Mortar FEM** (Bernardi–Maday–Patera / Wohlmuth) upgrading `femcore::transfer.rs`; plus **coupled multiphysics adjoints** across `ems <-> dfs` and `ems + sms` (direct optomechanical $g_0$ shape/topology optimization).

### H. Adjoint Optimization, Meshing, AMR & Core `femcore` HPC
* **Foundational Algebraic-Topological & Equilibrated Error Structures:** G. Kron (*Tensor Analysis of Networks*, 1939 **Diakoptics** / substructuring DDM), E. Tonti (1975 cell complexes), and **J. L. Synge (1957) / A. M. Arthurs (1970) / D. Braess & J. Schöberl (2008)** equilibrated stress/flux bounds extending `femcore::rt` beyond electrostatics to `nyx-sms` elasticity (`R6f` anchor-loss) and `nyx-ems` Maxwell.
* **Goal-Oriented Dual-Weighted Residual (DWR) AMR:** R. Becker & R. Rannacher (*Acta Numer.* **10**, 1–102, 2001) reusing ADR 142 discrete adjoints to target AMR directly at $Q$-factor, $S_{21}$, $g_0$, thermal hotspots, and `R6f` stress singularities across all physics.
* **Optimization Upgrades (`femcore::linalg::{opt,sens}`, `femcore::topology`):**
  * **Seyranian–Lund–Olhoff (1994)** subgradient sensitivities for coalescing/repeated eigenvalues (preventing optimization chatter at symmetric-cavity or bandgap degeneracies).
  * **Svanberg (2002) GCMMA** & primal-dual interior-point NLP (**Wächter–Biegler IPOPT 2006**) replacing coordinate-wise dual bisection in `opt.rs` for many-constraint photonic/MEMS design.
  * **Wang–Lazarov–Sigmund (2011)** 3-field robust fabrication tolerance + **Zhou–Lazarov–Wang–Sigmund (2015)** min-feature constraints + **Allaire–Jouve–Toader (2004)** level-set topology + **Hadamard (1908) / Sokolowski–Zolesio** continuous shape derivatives + biharmonic mesh morphing.
* **3D Meshing, Curved Untangling & CAD (`geom`, `femcore::meshing`, `BUG-OMC-3`, `R30`, `R32`/`R33`):**
  * **H. Si (2015 TetGen) & J. R. Shewchuk** 3D constrained Delaunay tetrahedralization with sharp-feature protection + **Geuzaine–Remacle / Schöberl** advancing-front + periodic surface-mesh copying (resolving BCC lattice-cutting notch rounding `BUG-OMC-3` and arbitrary 3D periodic face congruence `R30`).
  * **Toulorge–Geuzaine–Remacle (2013)** high-order curved mesh untangling (`R32`/`R33`) & **Piegl–Tiller** NURBS/B-spline freeform curves/surfaces in `geom`.
* **HPC Direct/Iterative Scaling (`femcore::linalg::{blr,direct,driver}`):** **BLR2 / UFLR / HSS-multifrontal** (Amestoy et al. 2017/2019; Xia et al. 2010) extending `blr.rs` Schur updates to true near-linear flops/memory + **Carson–Higham (2018)** `f32`/`f64` **GMRES-IR** sparse-direct mixed precision (2× memory/bandwidth savings at full `f64` accuracy).
