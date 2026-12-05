---
type: decision
id: "0002"
status: active
owned_files:
  - crates/geom/src/model.rs
  - crates/geom/src/labels.rs
  - crates/nyx-engine/src/geomdesc.rs
---
# 0002: Geometry as Serializable Named Feature List

## Decision
Geometry is a serializable `geom::model::FeatureList` evaluated deterministically into named domains and persistent boundary selectors — never creation-order integers or opaque CAD handles.

## Constraints & Rules
- Every `Op` variant in `geom::model` has an exhaustive descriptor in `nyx-engine::geomdesc::kind_of` generating schemas, MCP/engine commands, and GUI forms identically.
- Selectors and compiled `LabelMap`s survive parameter edits across GUI, `.nys` scripts, and headless workers.
- Pinned by `crates/nyx-engine/tests/it/geomdesc.rs` and `crates/geom/tests/contracts.rs`.
