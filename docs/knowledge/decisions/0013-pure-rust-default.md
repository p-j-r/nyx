---
type: decision
id: "0013"
status: active
owned_files:
  - Cargo.toml
  - rust-toolchain.toml
  - .gitignore
---
# 0013: Pure-Rust Default Build (Zero C/Python Runtime SDKs)

## Decision
Default builds (`cargo build --release`) are 100% pure Rust with no runtime Python, C/C++ compiler, `hdf5-metno`/`hdf5.dll`, `zstd-sys`, `openssl-sys`, `aws-lc-sys`, or MPI-IO required to compile or ship `nyx`.

## Constraints & Rules
- Pin toolchain in `rust-toolchain.toml` (`1.99.1`) and enforce `-sys` / C-crypto bans via `cargo tree` + `deny.toml` + `license_audit`.
- HDF5 I/O uses pure-Rust `hdf5-pure` + `flate2/zlib-rs`.
- `*.py` is git-ignored except explicit allowlists in `.gitignore` (`tools/vvuq_telemetry.py`, `tools/verify_tutorials_and_benchmarks.py`, `tools/vvuq_release_gate.py`, `tools/test_vvuq_release_gate.py`, and the `python/` `nyx-photonics` RPC client package).
- Any future native solver backend (MUMPS/METIS/PARDISO) must be strictly opt-in behind Cargo features.
