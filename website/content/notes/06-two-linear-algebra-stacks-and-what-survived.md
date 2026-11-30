+++
title = "Two Linear Algebra Stacks, What Survived, and What Failed in Practice"
date = 2026-11-27
description = "Why nyx carried two sparse solver stacks during refactoring, which older routines outperformed generic replacements on real physics, and which ported solvers sit unused today."

[extra]
note_number = "06"
crates = "femcore::linalg · driver · arnoldi_real · amg_elastic"
reading_time = "7 min"
+++

During the workspace restructure (`ADR 0008`), `femcore` temporarily carried two complete sparse linear-algebra stacks. The original modules (`sparse`, `csparse`, `linalg`, `amg`, `eigen`, `lobpcg`) had grown alongside the physics crates with separate real and complex matrix types. Alongside them sat `femsolve`, a clean-room BSD-2-Clause solver library with generic real/complex Krylov–Schur restarts, smoothed-aggregation multigrid, and fixed-chunk parallel reductions.

Merging `femsolve` into `femcore::linalg::driver` (`ADR 0033`) removed duplicate sparse matrix formats—but benchmarking against real waveguides, resonators, and 3D structures proved that three older routines still beat their textbook replacements. We kept what measured fastest and most accurately.

## 1. Three Legacy Choices That Stayed in Service

{{ <interactive_figure src="figures/interactive/solver_dispatch.html" number="FIG A1" title="Interactive Colorfigure: Linear-Algebra Dispatch and Retained Solvers" meta="Colorfigures · 3D Orbit" caption="Switch **Workload** between lossless waveguides, 3D elasticity, 3D EM cavities, and tested-on-shelf solvers, or click **Trigger LU fallback** to trace the `LBL^H` backward-residual guard." height="560" /> }}

### Real Block Arnoldi (`arnoldi_real`) for Lossless Waveguides

A lossless 2D waveguide with tilted crystal anisotropy produces a real, non-symmetric eigenvalue pencil. Routing that solve through a generic complex Krylov–Schur solver injected spurious imaginary parts of `1e-8` to `1e-5` relative magnitude, stalling convergence on large meshes.

`nyx` therefore kept `arnoldi_real::eigs_general` behind `driver::eigs_general`. Keeping arithmetic real preserves exact zero imaginary parts on true guided modes while surfacing legitimate leaky conjugate pairs cleanly. Whenever `eigs_general` finds any converged root with $|\mathrm{Im}\,\theta| > 10\,\mathrm{tol}\,|\theta|$ inside the `nev + 2` window, it sets `complex_found` so `nyx-ems` promotes the solve to the full complex eigensolver (`modes_complex`).{% <sidenote id="sn-06-complex" label="1"> %}Contract test `a_converged_complex_pair_of_a_real_pencil_is_reported_and_never_dropped` in `crates/femcore/tests/linalg_contract.rs` ensures conjugate waveguide pairs are never silently discarded.{% </sidenote> %}

### Elasticity Algebraic Multigrid (`amg_elastic`)

Solid mechanics multigrid differs sharply from scalar Laplace multigrid: coarse spaces must preserve all six 3D rigid-body translations and rotations, coarsen quadratic `P2` systems through a `P1` first coarse level, and store inner-cycle operators in `f32` (`Csr32`) for Chebyshev smoothing. Because the existing `amg.rs` already solved 3D elasticity benchmarks in `2.8–3.1 s` (`33.7 s` on baseline 3D eigenproblems), we retained it directly as `femcore::linalg::amg_elastic`.

### Column-Parallel Complex Back-Substitutions (`par_solve_min_n = 5000`)

The ported solver ran triangular solves sequentially because `faer 0.24.4` took `~1.4 s` for parallel multi-right-hand-side solves versus `12 ms` sequentially on a `64,000`-unknown scalar benchmark. Yet `csparse::CSolver::solve_many` had used a different trick: dispatching independent sequential column solves across Rayon worker threads once unknowns pass `5,000`.

Timed on a `35,465`-unknown `P2` waveguide with PML (`ADR 0033`), pure sequential solves took `1.033 s`, compared to `0.963 s` in the legacy stack. Restoring column-parallel dispatch dropped solve time to **`0.914 s`** with identical six-digit effective indices (`NYX_PAR_SOLVE_MIN_N` controls this threshold).

{% <callout title="How Cancel Unwinds a Generic Krylov Loop" kind="note"> %}
Because the solver operator traits return vectors rather than `Result`, stopping a stalled Krylov solve mid-step uses a narrow boundary in `driver.rs`. Every operator multiply checks the shared cancel flag and raises a private `CancelUnwind` panic payload, which `driver.rs` catches immediately and turns into `Err("cancelled")`.
{% </callout> %}

## 2. Where Textbook Expectations Lost to Benchmarks

{{ <interactive_figure src="figures/interactive/matrix_structure.html" number="FIG 08" title="Interactive Colorfigure: Sparse Matrix Structure and Fill-In" meta="Colorfigures · 3D Orbit" caption="Compare Nédélec edge-edge, coupling, and node-node sparsity blocks, toggle fill orderings (**Order**), and click **Factorise** to inspect how fill-in grows inside direct solves." height="560" /> }}

- **`AMD` beat nested dissection (`Auto`) on 3D elasticity:** `FillOrdering::Auto` runs symbolic analysis twice and picks nested dissection whenever factor fill is lower. While nested dissection cut fill by `30%` on 3D scalar Laplacians, Approximate Minimum Degree (`AMD`) beat `Auto` by **`2–3×`** in real runtime on `205,479`-unknown `P2` elasticity under parallel Cholesky (`4.68 s` and `10.92 s` vs. `13.46 s` and `17.78 s`). `AMD` stays the elasticity default.
- **Symmetric indefinite `LBL^H` / `Sym LBL^T` broke the 3D EM bottleneck (`ADR 0117`):** Unsymmetric `COLAMD` LU stored both $L$ and $U$ for 3D $P\_2$ Nédélec curl-curl cavities. Enabling `faer` supernodal Bunch–Kaufman `LBL^H` (Hermitian/symmetric) and `Sym LBL^T` (non-conjugate complex-symmetric PML/IBC matrices) with a 1-vector backward residual check (`<= 1e-8`) cut factor memory by **`76%–77%`** and accelerated factorisation **`4–8×`**, falling back automatically to LU if any inter-supernode pivot fails.
- **Thin shells still defeat smoothed-aggregation `LOBPCG`:** Above `80,000` 3D unknowns, `Auto` tries `AMG`-preconditioned `LOBPCG` for the lowest eigenmodes. On thin two-element shells, smoothed aggregates lock and trip `LobpcgOptions::stall_gain`, falling back cleanly to sparse direct factorisation and logging the switch.

## 3. Clean-Room Solvers Still Sitting on the Shelf

Every routine ported in `docs/ports/solvers/PROVENANCE.md` was written clean-room from PETSc/SLEPc specifications and numerical literature without reading LGPL/CeCILL solvers (`BLOPEX`, `MUMPS`). Several well-tested solvers inside `femcore::linalg` pass unit tests yet are **not selected automatically in physics runs**:

- `ILU` / `ICC`, additive Schwarz (`schwarz`), `fieldsplit`, `Jacobi–Davidson`, contour eigensolvers (`contour` / `nep`), `Chebyshev` polynomial filtering (`chebfsi`), `ADS` $H(\mathrm{div})$ auxiliary-space preconditioning, and `BLR`/`HODLR` low-rank factorisations.
- The standalone `P2` Nédélec Hiptmair–Xu auxiliary-space solver `AmsP2` (`crates/femcore/tests/linalg/fr16.rs`), verified on 3D curl-curl systems while `nyx-ems::cavity` stays on `ShiftedFactorization` (`LBL^H` / `Sym LBL^T`) until large-scale iterative cavity preconditioning is wired in (`ADR 0117`).
