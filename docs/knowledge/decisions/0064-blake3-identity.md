---
type: decision
id: "0064"
status: active
owned_files:
  - crates/nyx-store/src/util.rs
  - crates/nyx-engine/src/engine.rs
  - crates/geom/src/math.rs
---
# 0064: `b3:` Persisted BLAKE3 Identity vs Ephemeral Cache Keys

## Decision
Every persisted content-addressed hash uses **`b3:` + 32 lowercase hex digits of BLAKE3** (`nyx_store::util::hash_bytes`), while in-memory ephemeral cache keys (`mesh_key`, generation counters) stay separate and are never persisted to disk.

## Constraints & Rules
- Compute hashes from canonical/streaming byte representations (streaming `Blake3Hasher` without allocating duplicate whole-mesh `Vec<u8>` buffers).
- Cache immutable `BaseLibrary` hashes once at load rather than re-serializing all TOML materials during sweeps.
