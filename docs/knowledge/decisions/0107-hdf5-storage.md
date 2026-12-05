---
type: decision
id: "0107"
status: active
owned_files:
  - crates/nyx-storage/src/lib.rs
  - crates/nyx-storage/src/writer.rs
  - crates/nyx-storage/src/reader.rs
  - crates/nyx-engine/src/h5io.rs
---
# 0107: Pure-Rust HDF5 Layout v4 (`Shuffle+LZF`) & Zero-Copy Views

## Decision
Simulation meshes, multi-mode complex fields, per-cell fields (`cell_order`, consolidating ADR `0099`/`0119`), eigenvalues, and provenance are stored in HDF5 layout v4 (`nyx-results`) using 100% pure-Rust `hdf5-pure` + `flate2/zlib-rs`, defaulting to chunked `Shuffle + LZF` (`L2ShuffleLzfPacked`) for fast parallel/streaming I/O without C `HDF5_DIR` dependencies.

## Constraints & Rules
- Apply `with_lzf()` uniformly under `L2ShuffleLzfPacked` (never fallback `Deflate(3)` on mesh/nodal arrays) and store `.h5` entries uncompressed (`Stored`) inside `.nyx` ZIP archives.
- Enforce `ReadBudgetConfig` (`checked_mul`, `max_solutions`, Kani `K2`, Bolero `fuzz_nyx_storage`) on untrusted HDF5 reads.
- Omit non-deterministic `created_utc` attributes from HDF5 outputs; use lifetime-borrowed `&[f64]` write views (`ResultsFileView<'a>` / `write_results_v4_view`), typed `/extensions_json`, rank-1 streaming `cell_fields_packed` (`@logical_shape_tail`), `compute_cell_fields` opt-out skip when `!save_fields` without `post_analyses`, and single-stage atomic `results_file` swaps while keeping `h5py` cross-reader parity.
