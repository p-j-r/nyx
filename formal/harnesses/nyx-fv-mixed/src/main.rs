// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Whole-process AArch64 static CLI harness exercising `nyx-fv-mixed` over binary stdin/stdout
//! (`ElfRunsTo` verification boundary: `28`-byte request or tag-dispatched pure operations).

use std::io::{self, Read, Write};
use nyx_fv_mixed::*;

fn read_u32_le(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

fn write_u32s<W: Write>(w: &mut W, vals: &[u32]) -> io::Result<()> {
    for &v in vals {
        w.write_all(&v.to_le_bytes())?;
    }
    Ok(())
}

fn main() {
    let mut buf = [0u8; 64];
    let mut n = 0usize;
    let mut stdin = io::stdin().lock();
    loop {
        match stdin.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => {
                n += k;
                if n == buf.len() {
                    break;
                }
            }
            Err(_) => std::process::exit(2),
        }
    }
    if n == 0 {
        std::process::exit(1);
    }
    let mut stdout = io::stdout().lock();
    match buf[0] {
        // op 0: sorted_tri_face [u32; 3] -> 12 bytes
        0 if n == 13 => {
            let mut out = [0u32; 3];
            nyx_fv_sorted_tri_face(read_u32_le(&buf[1..5]), read_u32_le(&buf[5..9]), read_u32_le(&buf[9..13]), &mut out);
            let _ = write_u32s(&mut stdout, &out);
        }
        // op 1: d3_perm_u32 [u32; 3] -> 1 byte
        1 if n == 13 => {
            let p = nyx_fv_d3_perm_u32(read_u32_le(&buf[1..5]), read_u32_le(&buf[5..9]), read_u32_le(&buf[9..13]));
            let _ = stdout.write_all(&[p]);
        }
        // op 2: d3_apply_u32 (perm, [u32; 3]) -> 12 bytes
        2 if n == 14 => {
            let mut out = [0u32; 3];
            nyx_fv_d3_apply_u32(buf[1], read_u32_le(&buf[2..6]), read_u32_le(&buf[6..10]), read_u32_le(&buf[10..14]), &mut out);
            let _ = write_u32s(&mut stdout, &out);
        }
        // op 3: d4_dihedral_u32 [u32; 4] -> 1 byte
        3 if n == 17 => {
            let d = nyx_fv_d4_dihedral_u32(read_u32_le(&buf[1..5]), read_u32_le(&buf[5..9]), read_u32_le(&buf[9..13]), read_u32_le(&buf[13..17]));
            let _ = stdout.write_all(&[d]);
        }
        // op 4: d4_apply_u32 (d, [u32; 4]) -> 16 bytes
        4 if n == 18 => {
            let mut out = [0u32; 4];
            nyx_fv_d4_apply_u32(buf[1], read_u32_le(&buf[2..6]), read_u32_le(&buf[6..10]), read_u32_le(&buf[10..14]), read_u32_le(&buf[14..18]), &mut out);
            let _ = write_u32s(&mut stdout, &out);
        }
        // op 5: canonical_quad_by_keys_u32 ([u32; 4], [u32; 4]) -> 1 + 16 bytes
        5 if n == 33 => {
            let mut out = [0u32; 4];
            let d = nyx_fv_canonical_quad_by_keys_u32(
                read_u32_le(&buf[1..5]), read_u32_le(&buf[5..9]), read_u32_le(&buf[9..13]), read_u32_le(&buf[13..17]),
                read_u32_le(&buf[17..21]), read_u32_le(&buf[21..25]), read_u32_le(&buf[25..29]), read_u32_le(&buf[29..33]),
                &mut out,
            );
            let _ = stdout.write_all(&[d]);
            let _ = write_u32s(&mut stdout, &out);
        }
        // op 6: canonical_quad_face [u32; 4] -> 16 bytes
        6 if n == 17 => {
            let mut out = [0u32; 4];
            nyx_fv_canonical_quad_face(read_u32_le(&buf[1..5]), read_u32_le(&buf[5..9]), read_u32_le(&buf[9..13]), read_u32_le(&buf[13..17]), &mut out);
            let _ = write_u32s(&mut stdout, &out);
        }
        _ => std::process::exit(1),
    }
}
