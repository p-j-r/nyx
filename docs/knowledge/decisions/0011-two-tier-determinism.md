---
type: decision
id: "0011"
status: active
owned_files:
  - crates/femcore/src/par.rs
  - crates/femcore/src/linalg/par.rs
  - crates/femcore/src/linalg/driver/direct.rs
  - docs/knowledge/concepts/two-tier-determinism.md
---
# 0011: Shared Rayon Pool & Two-Tier Determinism

## Decision
Use one global Rayon pool clamped to cgroup/affinity/`NYX_THREADS`, deterministic fixed-chunk reductions, and **Two-Tier Determinism**:
- **Tier A (default, `determinism_mode = "same_threads"`):** Same `NYX_THREADS` + `NYX_FACTOR_THREADS` gives bitwise `0 ULP` output while allowing measured-faster multicore sparse/dense factorizations across thread counts (calibrated in [`two-tier-determinism.md`](../concepts/two-tier-determinism.md)).
- **Tier B (strict, `NYX_DETERMINISTIC_FACTOR=1`, `"strict_0ulp"`):** Forces `Par::Seq` sparse/dense factorizations + compensated double-double IR for cross-thread `0 ULP`.

## Constraints & Rules
- Preserve measured-faster defaults: `ThreadPolicy::default().solve = Threads::Sequential` and `on_factor_pool()` cap `min(threads, 8)`.
- Record `determinism_mode` in `vvuq_report.v1` and `RunRecord.runtime`.
