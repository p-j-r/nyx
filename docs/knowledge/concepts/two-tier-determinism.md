---
type: concept
status: active
owned_files:
  - crates/femcore/src/par.rs
  - crates/femcore/src/linalg/par.rs
  - crates/femcore/src/linalg/driver/direct.rs
decisions:
  - ../decisions/0011-two-tier-determinism.md
---
# Two-Tier Determinism & Thread Policy

## Two Tiers
1. **Tier A — Default Production Mode (`determinism_mode = "same_threads"`):**
   - Fixed `NYX_THREADS` + `NYX_FACTOR_THREADS` produces bitwise identical (`0 ULP`) results via a single shared Rayon pool, deterministic chunking, and fixed elimination ordering.
   - Across differing thread counts, physical Quantities of Interest (eigenfrequencies, S-parameters, capacitances) agree within solver tolerance (`<= 1e-11` relative on well-conditioned systems).
2. **Tier B — Strict Cross-Thread Mode (`NYX_DETERMINISTIC_FACTOR=1`, `determinism_mode = "strict_0ulp"`):**
   - Forces sequential `Par::Seq` sparse/dense `faer` factorizations and compensated double-double iterative refinement for exact cross-thread-count bitwise (`0 ULP`) parity.

## Measured Fast Paths & Crossover Calibration
- **Preserved (`direct.rs`, `par.rs`):** `ThreadPolicy::default().solve = Threads::Sequential` (1T multi-RHS triangular solves outperform parallel `faer 0.24.4` solves) and `on_factor_pool()` caps sparse factorization threads at `min(threads, 8)`.
- **Benchmark Table (Populated in Phase 2 Step 2.0):** `PAR_FACTOR_MIN_N` / `PAR_FACTOR_MIN_NNZ` must only enable multicore sparse factorization where measured `faer 0.24.4` wall-clock benchmarks (`1T` vs `4T`/`6T`/`8T`) prove speedup.
