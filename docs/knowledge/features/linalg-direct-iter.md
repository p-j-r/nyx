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
- Direct & sparse: `crates/femcore/src/linalg/{faer_glue,direct,csr,blr,mixed,hmat2d}.rs`
- Iterative / eigensolvers: `crates/femcore/src/linalg/{amg,amg_elastic,ams,arnoldi_real,eps,lobpcg,nleigs,prom,equilibrate,ksp}.rs` · `warm.rs`

## Invariants
- Only `faer_glue.rs`, `direct.rs`, `mixed.rs`, `driver/dense.rs`, and `hmat2d.rs` import `faer`; physics crates call the driver facade (`CancelUnwind`, `solve_checked`, `clear_upper_vector_state` AVX `vzeroupper`).
- Keep `ThreadPolicy::default().solve = Threads::Sequential` and `on_factor_pool()` cap `<= 8`; drop `SymLblt`/`f32` factor buffers before fallback to avoid 2x peak RAM spikes.
- `warm.rs` is strictly opt-in (`reuse: "warm"`, tagged `exploratory: true`).

## Known Limits
- `PAR_FACTOR_MIN_N` crossover calibration, unconditional double-double IR gating, and `gpu_ctx` vs `gpu-linalg` feature split are addressed in Phase 2.
