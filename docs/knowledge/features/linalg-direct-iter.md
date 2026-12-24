---
type: reference
status: active
crate: femcore
owned_files:
  - crates/femcore/src/linalg
  - crates/femcore/src/par.rs
  - crates/femcore/src/warm.rs
do_not_touch:
  - crates/geom/src
tests:
  - cargo test --release -p femcore --locked --test linalg_contract --test linalg
  - cargo test --release -p femcore --locked --features portable-kernels --test portable_kernels
decisions:
  - ../decisions/0011-two-tier-determinism.md
  - ../decisions/0013-pure-rust-default.md
---
# Linear Algebra Drivers, Iterative Solvers & `wgpu` Context

## Entry Points
- Facade: `crates/femcore/src/linalg/driver/{mod,direct,eigs,dense,cancel,p2_ams}.rs`
- Direct & sparse: `crates/femcore/src/linalg/{faer_glue,direct,csr,blr,mixed,hmat2d}.rs` (including public `dense_sym_lblt_solve` non-conjugate symmetric solver and real-SPD/Hermitian guard on `HMatrix2d`)
- Iterative / eigensolvers / rational sweeps / fast transforms: `crates/femcore/src/linalg/{aaa,amg,amg_elastic,ams,arnoldi_real,eps,fft2d,lobpcg,nleigs,prom,equilibrate,ksp}.rs` · `warm.rs` (including right-preconditioned `GcroDr` and 2D DST/DCT Precorrected-FFT kernels backing `ems::planar_ie`)
- GPU & device abstraction: `crates/femcore/src/linalg/{gpu,gpu_ctx}.rs` (`gpu`); `crates/femcore/src/linalg/{device,gpu_linalg}.rs` (`gpu-linalg`)

## Invariants
- Only `faer_glue.rs`, `direct.rs`, `mixed.rs`, `driver/dense.rs`, and `hmat2d.rs` import `faer`; physics crates call the driver facade (`CancelUnwind`, `solve_checked`, `clear_upper_vector_state` AVX `vzeroupper`).
- Keep `ThreadPolicy::default().solve = Threads::Sequential` and `on_factor_pool()` cap `<= 8`; drop `SymLblt`/`f32` factor buffers before fallback to avoid 2x peak RAM spikes.
- `FillOrdering::Auto` uses `Amd` when `avg_nnz_per_row < 35 && n < 20_000`; `Amg`/`Ams` default to `SmootherKind::Auto` (`Chebyshev { degree: 2 }` at `n >= 20_000` with runtime `GaussSeidel` fallback, `GaussSeidel` below threshold).
- Iterative refinement (`refine_solves` above `60k`) is amortized/latched on pivot growth, first-RHS check, or `NYX_DETERMINISTIC_FACTOR=1` under `decisions/0011-two-tier-determinism.md`.
- Block Krylov-Schur (`eps/krylov_schur.rs`) on a non-Hermitian pencil widens a default-size basis to `nev + 10·block` after 5 restarts without convergence (a caller's `ncv` or memory cap is kept), and stops after 12 stalled restarts when only the null space `λ = 0` is left among the wanted eigenvalues; null vectors are never returned as modes.
- `warm.rs` is strictly opt-in (`reuse: "warm"`, tagged `exploratory: true`).

## Known Limits
- Device-abstracted Krylov (`femcore::linalg::device`) and `gpu_linalg.rs` compile under `--features gpu-linalg`, while `gpu_ctx.rs` handles `--features gpu` runtime discovery cleanly without WGSL linear-algebra pipeline overhead.
