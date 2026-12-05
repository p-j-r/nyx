---
type: decision
id: "0010"
status: active
owned_files:
  - crates/femcore/src/vvuq.rs
  - crates/geom/golden
  - crates/nyx-dfs/tests/golden
  - crates/nyx-sms/tests/golden
  - crates/nyx-ems/tests/golden
  - benchmarks/validation
---
# 0010: Golden Files & ASME V&V 20 Verification Oracles

## Decision
Golden baselines and frozen `.fmsh` solver-only R22 fixtures are numerical oracles — **never** regenerate a golden baseline (`NYX_WRITE_GOLDEN=1`) to mask an unexplained solver change.

## Constraints & Rules
- Separate epistemic discretization bounds (`roache_gci`, Prager–Synge `EpistemicInterval`) from aleatoric UQ variance (`ASME V&V 20`, consolidating ADRs `0131`–`0133`).
- PDE-level Method of Manufactured Solutions (`UniformSource` / `SourceField<D>`) must remain zero-overhead in production.
- Frozen `.fmsh` R22 solver oracles stay strictly `#[cfg(test)]` under `nyx-ems/tests/it/golden.rs` and `femcore/tests/contracts.rs`.
- Updates to a golden require documented root-cause analysis in the commit message.
