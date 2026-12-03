// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Thin monomorphization harness exporting `nyx_storage::budget_core` routines
//! for AArch64 ELF formal verification (Track A1-pure, ADR 155).

use nyx_storage::budget_core::{
    account_budget_bytes_core, capped_solution_capacity_core, check_shape_budget_core,
    packed_1d_slice_range_core, packed_5d_slice_bytes_core, packed_shape_from_tail_core,
    validate_solution_count_core,
};

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_account_budget_bytes(
    total: u64,
    add: u64,
    max_total: u64,
    out: &mut u64,
) -> u8 {
    match account_budget_bytes_core(total, add, max_total) {
        Ok(next) => {
            *out = next;
            0
        }
        Err(e) => e as u8,
    }
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_validate_solution_count(
    raw_n: i64,
    min_bps: u64,
    max_sol: u64,
    file_bytes: u64,
    out: &mut u64,
) -> u8 {
    match validate_solution_count_core(raw_n, min_bps, max_sol, file_bytes) {
        Ok(n) => {
            *out = n;
            0
        }
        Err(e) => e as u8,
    }
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_capped_solution_capacity(
    n_sol: u64,
    max_sol: u64,
    file_bytes: u64,
) -> u64 {
    capped_solution_capacity_core(n_sol, max_sol, file_bytes)
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_packed_5d_slice_bytes(
    s0: u64,
    s1: u64,
    s2: u64,
    s3: u64,
    s4: u64,
    mode_idx: u64,
    max_ds: u64,
    out: &mut [u64; 2],
) -> u8 {
    match packed_5d_slice_bytes_core([s0, s1, s2, s3, s4], mode_idx, max_ds) {
        Ok((elems, bytes)) => {
            out[0] = elems;
            out[1] = bytes;
            0
        }
        Err(e) => e as u8,
    }
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_packed_1d_slice_range(
    flat_len: u64,
    t0: i64,
    t1: i64,
    t2: i64,
    t3: i64,
    mode_idx: u64,
    max_ds: u64,
    out: &mut [u64; 3],
) -> u8 {
    match packed_1d_slice_range_core(flat_len, [t0, t1, t2, t3], mode_idx, max_ds) {
        Ok((elems, bytes, start)) => {
            out[0] = elems;
            out[1] = bytes;
            out[2] = start;
            0
        }
        Err(e) => e as u8,
    }
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_packed_shape_from_tail(
    flat_len: u64,
    t0: i64,
    t1: i64,
    t2: i64,
    t3: i64,
    out_dims: &mut [u64; 5],
    out_needs_nsol: &mut u8,
) -> u8 {
    match packed_shape_from_tail_core(flat_len, [t0, t1, t2, t3]) {
        Ok((dims, needs_nsol)) => {
            *out_dims = dims;
            *out_needs_nsol = if needs_nsol { 1 } else { 0 };
            0
        }
        Err(e) => e as u8,
    }
}

/// # Safety
/// When `len > 0`, `ptr` must be valid, 8-byte aligned, and point to `len` readable `u64` words.
#[inline(never)]
#[no_mangle]
pub unsafe extern "C" fn nyx_fv_check_shape_budget(
    ptr: *const u64,
    len: usize,
    elem_bytes: u64,
    max_ds: u64,
    out: &mut u64,
) -> u8 {
    let shape: &[u64] = if len == 0 {
        &[]
    } else {
        // SAFETY: Upheld by caller contract documented on `nyx_fv_check_shape_budget`.
        unsafe { core::slice::from_raw_parts(ptr, len) }
    };
    match check_shape_budget_core(shape, elem_bytes, max_ds) {
        Ok(elems) => {
            *out = elems;
            0
        }
        Err(e) => e as u8,
    }
}
