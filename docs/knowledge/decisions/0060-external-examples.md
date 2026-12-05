---
type: decision
id: "0060"
status: active
owned_files:
  - examples
  - crates/nyx-engine/tests/it/examples.rs
  - crates/nyx-engine/tests/it/make_examples.rs
  - crates/app/src/examples.rs
---
# 0060: External `.nyx.json` Examples (Zero Built-In Chip Code)

## Decision
Solver crates (`femcore`, `nyx-dfs`, `nyx-sms`, `nyx-ems`, `nyx-analysis`) contain **zero** hardcoded device recipes or built-in chip generators. Reference projects live externally in `examples/*.nyx.json` and pass the workspace `examples` test.

## Constraints & Rules
- Update generated examples only intentionally via `cargo test --release -p nyx-engine --test it -- make_examples:: --ignored`.
- Public tutorials/examples must pass `website/site-prep --check` confidentiality scanning before web publishing.
