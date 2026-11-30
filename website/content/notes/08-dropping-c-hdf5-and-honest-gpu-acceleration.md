+++
title = "Dropping C HDF5, Fixed-Chunk Determinism, and Where the GPU Code Stands"
date = 2026-11-28
description = "Replacing libhdf5 and CMake with pure-Rust storage, keeping multi-core reductions bitwise reproducible, and clarifying WGSL shaders vs. long-term Rust GPU plans."

[extra]
note_number = "08"
crates = "nyx-storage · femcore::par · femcore::linalg::gpu · nyx-ems"
reading_time = "7 min"
+++

Many scientific Rust packages promise pure-Rust portability until results storage reintroduces `CMake`, a C compiler, and `libhdf5.so` or `hdf5.dll`. Early `nyx` builds linked `hdf5-metno`, forcing CI and contributors to configure `HDF5_DIR` while writing field files whose scattered layout scaled poorly on 3D quadratic meshes (`ADR 0107`).

In the old `L1LegacyGzip3` layout, exporting a `14`-mode 3D solve wrote $O(16 \times M)$ tiny B-tree datasets compressed with `Deflate(3)`. Files grew to `69–600 MB` with `1.07×–2.45×` compression on `cell_fields`, reading one quantity loaded the whole archive, and sweeps could not append checkpoints safely.

## 1. Pure-Rust `hdf5-pure` and a Packed 5D Layout

`ADR 0107` replaced `hdf5-metno` with `crates/nyx-storage`, built on pure-Rust `hdf5-pure` and SIMD `zlib-rs` (with `fast-deflate` disabled so C `zlib-ng` cannot enter the build). CI Gate `EC-00` proves zero C involvement by compiling with poisoned `CC`, `CXX`, and `CMAKE` variables.

Alongside the pure-Rust codec, switching to `FieldStorageLayout::L2ShuffleLzfPacked` solved file size and read speed:

{{ <interactive_figure src="figures/interactive/packed_hdf5_chunks.html" number="FIG A3" title="Interactive Colorfigure: Packed 5D HDF5 Chunks and Streaming" meta="Colorfigures · 3D Orbit" caption="Compare legacy `L1LegacyGzip3` scattered datasets against pure-Rust `L2ShuffleLzfPacked` (`[M, C, N_c, N_v, R]`), toggle **Byte-shuffle lanes**, or lift a single chunk with **Stream 1 mode**." height="560" /> }}

- All $M$ modes pack into one 5D HDF5 dataset, `/results/<physics>/cell_fields_packed`, shaped `[M, C, N_c, N_v, R]` (`R = 1` for real, `R = 2` for complex).
- Each mode fills one chunk `[1, C, N_c, N_v, R]` encoded with standard HDF5 byte-shuffle (`id = 2`) plus `LZF` (`id = 32000`), so vanilla Python `h5py` reads every file directly with zero custom filter plugins.
- Byte-shuffling IEEE-754 byte lanes before `LZF` shrank files **`3.2×`** (`16.3×` compression on 3D `Tet10` meshes) and sped up exports **`4.2×`** over `Deflate(3)`.
- Positional streaming (`open_streaming` + `ReadBudgetConfig`) extracts a single `60 MB` mode from a `600 MB` 3D file using `~57.2 MB` peak RAM delta while checking integer bounds before allocating buffers.

Because `phdf5` MPI-IO parallel writes were never active in practice, `H5Mode::Parallel` now stays an explicit zero-C stub, replaced by atomic file renames and per-point `SweepCheckpoint` saves.

## 2. Fixed-Chunk Parallelism & Determinism Boundaries

Standard parallel `.sum()` folds across Rayon threads change floating-point rounding order whenever work-stealing shifts chunks between CPU cores. `ADR 0011` fixes that inside `femcore::par` and `femcore::linalg::par` by splitting work into fixed-size chunks independent of `NYX_THREADS` and summing chunk partials in deterministic index order. Across electrostatics, adaptation, `DGTD`, `FDTD`, and reductions, `NYX_THREADS = 1` and `8` agree to zero Units in the Last Place (`0 ULP`).

{{ <interactive_figure src="figures/interactive/fixed_chunk_determinism.html" number="FIG A4" title="Interactive Colorfigure: Fixed-Chunk Parallelism and GPU Dispatch" meta="Colorfigures · 3D Orbit" caption="Switch **Reduction path** between fixed-size CPU chunks (`0 ULP` drift), dynamic `.sum()` work-stealing, and the `wgpu`/WGSL two-level shared-memory binary tree with CPU fallbacks." height="560" /> }}

Where small differences can still arise is documented explicitly:

- **Cross-CPU `BLAS`/`FMA` contraction:** Different SIMD instruction sets fuse multiply-adds differently (`--features portable-kernels` trades modest restart-multiply speed for `< 1e-13` cross-architecture parity).
- **Parallel 3D direct factorisations (`faer`):** On `9480093a`, parallel `faer` `LU`/`LDL^T` in 3D `ems` drifted by `3.59e-10` to `1.15e-7` between `1` and `8` threads. `FR-29` (`ADR 0125`) introduced fixed-chunk assembly trees and serial supernodal merges, cutting drift below `< 1e-13` (`bug5_ems_thread_determinism_drift` passing in CI).

## 3. Where the GPU Code Stands Today

`ADR 0146` added opt-in GPU acceleration—and it helps to state clearly what runs on the hardware today.

Default builds (`cargo build --release`) compile 100% pure Rust on CPU with zero GPU dependencies. Enabling `--features gpu` activates a portable `wgpu` runtime (Vulkan, DirectX 12, Metal) for time-domain `Study::Fdtd` and `Study::Dgtd` plus mixed-precision `AmgF32`/`SellCSigma` linear operators (`femcore::linalg::gpu`). Those compute kernels execute **WGSL shaders via `wgpu`**, not Rust code compiled directly to GPU bytecode.{% <sidenote id="sn-08-gpu-tree" label="1"> %}To stay deterministic across GPU threads, inner products avoid floating-point atomics and reduce through two-level workgroup shared-memory binary trees (`@workgroup_size(64)` and `256`).{% </sidenote> %}

Automatic fallback guardrails emit a `gpu_fallback_to_cpu` warning cleanly when needed:

- **Double precision support:** `backend = "auto"` runs `f32` on large linear time-domain grids (`>= 250,000` FDTD cells or `>= 50,000` DGTD DOFs) and selects `f64` only when nonlinear optics is active *and* the GPU supports `wgpu::Features::SHADER_F64`. Requesting `precision = "f64"` without `SHADER_F64` drops cleanly back to CPU `f64`.
- **CPU-only advanced time-domain features:** Multi-tier Local Time-Stepping (`n_lts_tiers > 1`) in `Dgtd` and dispersive Drude/Lorentz `ADE` poles run on the CPU today.

Because solvers talk only to abstract `Vector`, `DeviceLinearOperator`, and `DevicePreconditioner` traits (`femcore::linalg::device`), `wgpu`/WGSL gives immediate cross-vendor portability today while preparing cleanly for Rust-native GPU stacks (`CubeCL`, `rust-gpu`) as portable `f64` support matures.
