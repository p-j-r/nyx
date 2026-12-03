// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Thin monomorphization harness exporting unmodified `femcore::mesh::{mixed, cells}` routines
//! for AArch64 formal verification.

use femcore::mesh::cells::canonical_quad_face;
use femcore::mesh::mixed::{
    canonical_quad_by_keys, d3_apply, d3_perm_for_keys, d4_apply, d4_dihedral_for_keys,
    sorted_tri_face,
};

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_sorted_tri_face(a: u32, b: u32, c: u32, out: &mut [u32; 3]) {
    *out = sorted_tri_face([a, b, c]);
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_d3_perm_u32(k0: u32, k1: u32, k2: u32) -> u8 {
    d3_perm_for_keys([k0, k1, k2])
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_d3_apply_u32(perm: u8, v0: u32, v1: u32, v2: u32, out: &mut [u32; 3]) {
    *out = d3_apply(perm, [v0, v1, v2]);
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_d4_dihedral_u32(k0: u32, k1: u32, k2: u32, k3: u32) -> u8 {
    d4_dihedral_for_keys([k0, k1, k2, k3])
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_d4_apply_u32(
    d: u8,
    v0: u32,
    v1: u32,
    v2: u32,
    v3: u32,
    out: &mut [u32; 4],
) {
    *out = d4_apply(d, [v0, v1, v2, v3]);
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_canonical_quad_by_keys_u32(
    k0: u32,
    k1: u32,
    k2: u32,
    k3: u32,
    v0: u32,
    v1: u32,
    v2: u32,
    v3: u32,
    out: &mut [u32; 4],
) -> u8 {
    let (d, res) = canonical_quad_by_keys([k0, k1, k2, k3], [v0, v1, v2, v3]);
    *out = res;
    d
}

#[inline(never)]
#[no_mangle]
pub extern "C" fn nyx_fv_canonical_quad_face(q0: u32, q1: u32, q2: u32, q3: u32, out: &mut [u32; 4]) {
    *out = canonical_quad_face([q0, q1, q2, q3]);
}
