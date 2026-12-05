# nyx architecture

The live architecture knowledge base has moved to Google's Open Knowledge Format (OKF) at [`docs/knowledge/index.md`](../knowledge/index.md), verified automatically in pure Rust by `crates/nyx-engine/tests/layering.rs`.

| What | Where |
|---|---|
| **OKF Knowledge Base** (crate DAG, enduring architectural decisions, feature cards, concepts) | [`docs/knowledge/index.md`](../knowledge/index.md) |
| **Interface contracts** (persisted formats, JSON Schemas, wire exemplars) | [`contracts/`](contracts/README.md) |
| **Historical Nygard ADRs** (`0004..0154` frozen untouched archive) | [`../history/adr/README.md`](../history/adr/README.md) |
| **Early restructure plans & status logs** | [`../history/README.md`](../history/README.md) |
| **Pre-restructure rough-spot ledger (`R<n>`)** | [`ROUGH_SPOTS.md`](ROUGH_SPOTS.md) |

## Running the checks

```bash
cargo fmt --all -- --check
cargo test --release -p nyx-engine --locked --test layering --test contracts --test api_docs
cargo test --release -p femcore -p geom -p nyx-store -p nyx-mcp -p nyx-connect -p nyx-install --locked --test contracts
```

## Keeping it true

* Changing workspace crate edges updates `crates/nyx-engine/tests/layering.rs` and the Mermaid DAG in `docs/knowledge/index.md` together.
* Feature edits update the relevant OKF Feature Card in [`docs/knowledge/features/`](../knowledge/features/index.md) (no hard count cap; compact periodically).
* Breaking or additive changes to a persisted format or public contract update its exemplar and [`contracts/VERSIONS.md`](contracts/VERSIONS.md) in the same commit.
