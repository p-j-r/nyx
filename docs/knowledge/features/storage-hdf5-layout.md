---
type: reference
status: active
crate: nyx-storage
owned_files:
  - crates/nyx-storage/src
  - crates/nyx-engine/src/h5io.rs
  - crates/nyx-engine/src/results_file.rs
do_not_touch:
  - crates/geom/src
  - crates/nyx-store/src
tests:
  - cargo test --release -p nyx-storage --locked --test gates --test fuzz_nyx_storage
  - cargo test --release -p nyx-engine --locked --test h5
decisions:
  - ../decisions/0013-pure-rust-default.md
  - ../decisions/0026-workspace-layering.md
  - ../decisions/0107-hdf5-storage.md
---
# Pure-Rust HDF5 / XDMF Storage (`nyx-storage`)

## Entry Points
- `crates/nyx-storage/src/{lib,writer,reader,sweep,budget_core,xdmf}.rs`
- Engine bridge: `crates/nyx-engine/src/{h5io,results_file}.rs`

## Invariants
- Zero workspace dependencies (`&[]` leaf crate); pure-Rust `hdf5-pure` + `zlib-rs` with zero C/HDF5 SDK runtime dependencies.
- Layout v4 (`field_layout = "L2ShuffleLzfPacked"`), canonical `cell_order`, `fields_saved` toggle, deterministic root attributes (no `created_utc`), and strict `ReadBudgetConfig` (`checked_mul` overflow bounds, verified by Kani `K2` + Bolero + `h5py` cross-checks).

## Known Limits
- Phase 1/3 fixes `Deflate(3)` -> `with_lzf()`, eliminates double temp staging in `results_file.rs`, adds zero-copy borrowed write views in `nyx-storage`, and writes native cell blocks (`Tri`/`Quad`/`Tet`/`Prism`/`Hex`).
