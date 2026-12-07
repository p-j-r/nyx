// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated integration tests for `geom`.

#[path = "../common/mod.rs"]
mod common;

mod adversarial_soundness;
mod arc_fitting;
mod arrangement;
mod bvh;
mod cad_primitives_v3;
mod determinism;
mod dllp_quadrics;
mod fuzz_gds;
mod gds;
mod gds_3d_roundtrip;
mod goldens;
mod option15_acceptance;
mod planar;
mod props;
mod props3d;
mod refusals;
mod regressions_phase0;
mod selectors;
mod sheet_2d;
mod stack3d;
mod step_export;
mod stepb;
mod sweep_axes;
mod sweep_loft;
mod thick_sheet_stack;
mod velocity_ad;
mod wafer;
