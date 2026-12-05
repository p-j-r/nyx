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
- **Step 2.0 Benchmark Table (`faer 0.24.4`, release, numeric factorization ms `[1T, 4T, 6T, 8T]`, measured via `faer_024_factor_crossover_bench`):**

| Mesh / DOF | `CholeskyAmd` (`factor_nnz`: 1T / 4T / 6T / 8T) | `HermLblt` (`factor_nnz`: 1T / 4T / 6T / 8T) | `SymLblt` (`factor_nnz`: 1T / 4T / 6T / 8T) | `LuColamd` (`factor_nnz`: 1T / 4T / 6T / 8T) |
|---|---|---|---|---|
| **2D 5k** (`n=5,041`) | `133k`: **1.80** / 1.79 / 1.89 / 1.81 | `133k`: **1.55** / 1.64 / 1.53 / 1.53 | `133k`: **3.36** / 3.45 / 3.60 / 3.69 | `430k`: 6.48 / **5.96** / 6.34 / 7.34 |
| **2D 10k** (`n=10,201`) | `321k`: 5.23 / **5.16** / 5.47 / 5.30 | `321k`: **4.44** / 4.43 / 4.68 / 4.54 | `321k`: **9.92** / 10.0 / 10.0 / 9.85 | `1.56M`: **16.6** / 17.3 / 17.4 / 20.6 |
| **2D 20k** (`n=19,881`) | `934k`: **5.50** / 6.25 / 7.74 / 9.78 | `934k`: **8.45** / 41.4 / 72.7 / 158 | `934k`: **13.6** / 47.2 / 77.7 / 165 | `3.61M`: 44.7 / **37.7** / 41.0 / 47.6 |
| **2D 35k** (`n=34,969`) | `1.79M`: **10.6** / 11.2 / 13.1 / 15.8 | `1.79M`: **14.6** / 72.5 / 212 / 252 | `1.79M`: **28.4** / 98.3 / 212 / 238 | `7.50M`: **113** / 126 / 124 / 121 |
| **2D 50k** (`n=49,729`) | `2.69M`: **17.0** / 21.8 / 27.3 / 26.5 | `2.69M`: **24.7** / 218 / 169 / 419 | `2.69M`: **44.7** / 142 / 340 / 374 | `11.6M`: 173 / 179 / **146** / 182 |
| **2D 60k** (`n=60,025`) | `3.39M`: **22.0** / 33.3 / 33.8 / 39.4 | `3.39M`: **31.1** / 184 / 379 / 381 | `3.39M`: **56.0** / 315 / 254 / 540 | `14.8M`: 263 / 203 / 227 / **190** |
| **3D 5k** (`n=4,913`) | `77k`: **1.23** / 1.23 / 1.68 / 1.23 | `77k`: **1.16** / 1.81 / 1.73 / 1.30 | `77k`: **1.79** / 1.60 / 1.72 / 1.61 | `779k`: **14.5** / 15.1 / 14.1 / 15.8 |
| **3D 10k** (`n=9,261`) | `260k`: **2.72** / 3.24 / 4.39 / 4.80 | `260k`: **4.28** / 80.6 / 65.8 / 178 | `260k`: **7.25** / 51.7 / 138 / 164 | `2.58M`: 129 / 80.7 / **63.7** (`2.0x`) / 70.0 |
| **3D 20k** (`n=19,683`) | `754k`: **7.79** / 10.6 / 10.2 / 12.7 | `754k`: **11.6** / 114 / 281 / 303 | `754k`: **26.7** / 213 / 229 / 418 | `8.83M`: 1072 / 503 / 413 / **329** (`3.3x`) |
| **3D 35k** (`n=35,937`) | `1.93M`: **20.0** / 23.6 / 19.7 / 26.1 | `1.93M`: **27.5** / 224 / 564 / 690 | `1.93M`: **86.1** / 293 / 597 / 675 | `22.8M`: 4538 / 2071 / 1513 / **1355** (`3.3x`) |
| **3D 50k** (`n=50,653`) | `2.96M`: 30.5 / **30.0** / 37.3 / 36.3 | `2.96M`: **42.6** / 333 / 740 / 888 | `2.96M`: **132** / 650 / 756 / 1157 | `39.5M`: 6360 / 3023 / 2293 / **1910** (`3.3x`) |
| **3D 60k** (`n=59,319`) | `3.85M`: 38.8 / 43.8 / **36.9** / 47.0 | `3.85M`: **53.6** / 604 / 860 / 1190 | `3.85M`: **211** / 507 / 1083 / 1086 | `50.1M`: 13442 / 6073 / 4557 / **3677** (`3.7x`) |

- **Empirical Policy Derived from Measurements:**
  1. **`HermLblt` & `SymLblt` (`faer::intranode_lblt`):** Always run `Par::Seq` under `Threads::Global` — `4T..8T` is **5× to 41× slower** across all `5k..60k` 2D & 3D meshes.
  2. **`Cholesky` (`Llt`):** Key `Threads::Global` parallelism on `factor_nnz >= 4_000_000` (`PAR_CHOLESKY_MIN_FNNZ`), keeping all 2D/3D systems up through ~60k DOFs (`<= 3.85M` fill) on faster 1T while unlocking multicore on larger 3D meshes (`125k+`).
  3. **`LuColamd` (`ColamdLu`):** Key `Threads::Global` parallelism on `factor_nnz >= 2_500_000` (`PAR_LU_MIN_FNNZ`, unless `NYX_DETERMINISTIC_FACTOR=1`), unlocking `2.0x..3.7x` multicore speedups starting at 3D `10k` (`fnnz=2.58M`) instead of gating at `n = 60_000` while keeping small 2D/3D (`<= 1.56M`) strictly 1T.
