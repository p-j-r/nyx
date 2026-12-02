// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Thin monomorphization harness exporting `femcore::meshing::curve3` pure scalar
//! IEEE-754 Bernstein guard routines for AArch64 ELF formal verification (Track C1-FP, ADR 149).

use femcore::meshing::curve3::{
    bernstein_is_finite_pos_det, bernstein_margin_f64, bernstein_scalar_guard,
};

#[inline(never)]
#[no_mangle]
pub extern "C" fn fv_bernstein_is_finite_pos_det(det_s: f64) -> u8 {
    if bernstein_is_finite_pos_det(det_s) {
        1
    } else {
        0
    }
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn fv_bernstein_margin_f64(b_max_abs: f64) -> f64 {
    bernstein_margin_f64(b_max_abs)
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn fv_bernstein_scalar_guard(
    b_min: f64,
    b_max_abs: f64,
    sample_min: f64,
    threshold: f64,
    out_lb: &mut f64,
) -> u8 {
    let (verdict, lb) = bernstein_scalar_guard(b_min, b_max_abs, sample_min, threshold);
    *out_lb = lb;
    verdict as u8
}
