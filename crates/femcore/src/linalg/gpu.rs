// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared `wgpu` GPU context and adapter discovery ([`super::gpu_ctx`]), plus optional GPU
//! sparse linear-algebra kernels ([`super::gpu_linalg`], enabled via `--features gpu-linalg`).

pub use super::gpu_ctx::*;
#[cfg(feature = "gpu-linalg")]
pub use super::gpu_linalg::*;
