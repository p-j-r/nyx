// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Clean-room `bolero` fuzz and adversarial regression tests for binary/ASCII `.stl` and `.msh`
//! v4.1 PLC surface importers (zero panics, zero OOM, finite coordinates).

use femcore::meshing::import_plc::{
    parse_msh_v4_binary, parse_msh_v4_bytes, parse_stl_binary, parse_stl_bytes, ImportPlcOptions,
};

fn fuzz_opts() -> ImportPlcOptions {
    ImportPlcOptions {
        max_input_bytes: 1024 * 1024,
        max_vertices: 8192,
        max_triangles: 16384,
        ..Default::default()
    }
}

fn assert_finite_plc(plc: &femcore::meshing::cdt3d::PlcInput3) {
    assert!(!plc.verts.is_empty());
    assert!(!plc.tris.is_empty());
    for p in &plc.verts {
        assert!(p[0].is_finite() && p[1].is_finite() && p[2].is_finite());
    }
    for t in &plc.tris {
        for &vi in &t.v {
            assert!((vi as usize) < plc.verts.len());
        }
    }
}

fn minimal_binary_stl_cube() -> Vec<u8> {
    let pts = [
        [0.0f32, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let tris = [
        [0, 3, 2],
        [0, 2, 1],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [3, 7, 6],
        [3, 6, 2],
        [0, 4, 7],
        [0, 7, 3],
        [1, 2, 6],
        [1, 6, 5],
    ];
    let mut out = Vec::with_capacity(84 + 12 * 50);
    out.extend_from_slice(&[0u8; 80]);
    out.extend_from_slice(&12u32.to_le_bytes());
    for [a, b, c] in tris {
        out.extend_from_slice(&[0u8; 12]);
        for vi in [a, b, c] {
            for coord in pts[vi] {
                out.extend_from_slice(&coord.to_le_bytes());
            }
        }
        out.extend_from_slice(&0u16.to_le_bytes());
    }
    out
}

fn minimal_binary_msh_tetrahedron() -> Vec<u8> {
    let mut buf = Vec::new();
    buf.extend_from_slice(b"$MeshFormat\n4.1 1 8\n");
    buf.extend_from_slice(&1u32.to_le_bytes());
    buf.extend_from_slice(b"\n$EndMeshFormat\n");
    buf.extend_from_slice(b"$Nodes\n");
    for v in [1u64, 4, 1, 4] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    buf.extend_from_slice(&3i32.to_le_bytes());
    buf.extend_from_slice(&1i32.to_le_bytes());
    buf.extend_from_slice(&0i32.to_le_bytes());
    buf.extend_from_slice(&4u64.to_le_bytes());
    for t in 1..=4u64 {
        buf.extend_from_slice(&t.to_le_bytes());
    }
    for p in [
        [0.0f64, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ] {
        for c in p {
            buf.extend_from_slice(&c.to_le_bytes());
        }
    }
    buf.extend_from_slice(b"\n$EndNodes\n$Elements\n");
    for v in [1u64, 1, 1, 1] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    buf.extend_from_slice(&3i32.to_le_bytes());
    buf.extend_from_slice(&1i32.to_le_bytes());
    buf.extend_from_slice(&4i32.to_le_bytes());
    buf.extend_from_slice(&1u64.to_le_bytes());
    for v in [1u64, 1, 2, 3, 4] {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    buf.extend_from_slice(b"\n$EndElements\n");
    buf
}

#[test]
fn fuzz_import_plc_raw_bytes_no_panic_or_oom() {
    let opts = fuzz_opts();
    bolero::check!()
        .with_iterations(512)
        .for_each(|bytes: &[u8]| {
            if let Ok(plc) = parse_stl_bytes(bytes, &opts) {
                assert_finite_plc(&plc);
            }
            if let Ok(plc) = parse_stl_binary(bytes, &opts) {
                assert_finite_plc(&plc);
            }
            if let Ok(plc) = parse_msh_v4_bytes(bytes, &opts) {
                assert_finite_plc(&plc);
            }
            if let Ok(plc) = parse_msh_v4_binary(bytes, &opts) {
                assert_finite_plc(&plc);
            }
        });
}

#[test]
fn fuzz_import_plc_mutated_seeds_no_panic_or_oom() {
    let opts = fuzz_opts();
    let stl_seed = minimal_binary_stl_cube();
    let msh_seed = minimal_binary_msh_tetrahedron();
    bolero::check!()
        .with_type::<(bool, u16, u8, u8)>()
        .with_iterations(512)
        .for_each(|&(is_stl, offset, val, trunc_len)| {
            let base = if is_stl { &stl_seed } else { &msh_seed };
            let mut work = base.clone();
            if !work.is_empty() {
                let idx = (offset as usize) % work.len();
                work[idx] ^= val;
                if val & 1 == 1 && (trunc_len as usize) < work.len() {
                    work.truncate(work.len() - (trunc_len as usize).min(work.len()));
                }
            }
            if let Ok(plc) = parse_stl_bytes(&work, &opts) {
                assert_finite_plc(&plc);
            }
            if let Ok(plc) = parse_msh_v4_bytes(&work, &opts) {
                assert_finite_plc(&plc);
            }
        });
}

#[test]
fn adversarial_stl_and_msh_regressions_rejected_cleanly() {
    let opts = fuzz_opts();

    // 1. u32::MAX triangle count in binary STL (both blank and `"solid "` headers)
    for hdr in [b"\0\0\0\0\0\0".as_slice(), b"solid binary_trap"] {
        let mut bad = vec![0u8; 84];
        bad[..hdr.len()].copy_from_slice(hdr);
        bad[80..84].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(parse_stl_bytes(&bad, &opts).is_err());
    }

    // 2. Truncated binary STL claiming 12 triangles
    let mut trunc = minimal_binary_stl_cube();
    trunc.truncate(trunc.len() - 1);
    assert!(parse_stl_bytes(&trunc, &opts).is_err());

    // 3. NaN & Inf floats in binary STL
    for f in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
        let mut nan_b = minimal_binary_stl_cube();
        nan_b[96..100].copy_from_slice(&f.to_le_bytes());
        assert!(parse_stl_bytes(&nan_b, &opts).is_err());
    }

    // 4. Zero-area degenerate facets in binary STL -> rejected safely without panic
    let zero_area = vec![0u8; 84 + 50 * 4];
    let mut zero_stl = zero_area;
    zero_stl[80..84].copy_from_slice(&4u32.to_le_bytes());
    assert!(parse_stl_bytes(&zero_stl, &opts).is_err());

    // 5. Binary MSH v4.1 overflow & truncated block counts
    let mut oom_msh = Vec::from(b"$MeshFormat\n4.1 1 8\n".as_slice());
    oom_msh.extend_from_slice(&1u32.to_le_bytes());
    oom_msh.extend_from_slice(b"\n$EndMeshFormat\n$Nodes\n");
    oom_msh.extend_from_slice(&1u64.to_le_bytes());
    oom_msh.extend_from_slice(&(u64::MAX).to_le_bytes());
    oom_msh.extend_from_slice(&1u64.to_le_bytes());
    oom_msh.extend_from_slice(&1u64.to_le_bytes());
    assert!(parse_msh_v4_bytes(&oom_msh, &opts).is_err());

    // 6. Binary MSH v4.1 valid tet-only boundary extraction smoke
    let msh_tet = minimal_binary_msh_tetrahedron();
    let plc = parse_msh_v4_bytes(&msh_tet, &opts).expect("valid binary tet mesh");
    assert_eq!(plc.verts.len(), 4);
    assert_eq!(plc.tris.len(), 4);
}
