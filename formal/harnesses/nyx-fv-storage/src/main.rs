// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Whole-process AArch64 static CLI harness exercising `nyx-fv-storage` over binary stdin/stdout
//! so the static musl ELF retains all 7 `nyx_storage::budget_core` C-ABI symbols.

use nyx_fv_storage::*;
use std::io::{self, Read, Write};

fn read_u64_le(b: &[u8]) -> u64 {
    u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
}

fn read_i64_le(b: &[u8]) -> i64 {
    read_u64_le(b) as i64
}

fn write_u64s<W: Write>(w: &mut W, vals: &[u64]) -> io::Result<()> {
    for &v in vals {
        w.write_all(&v.to_le_bytes())?;
    }
    Ok(())
}

fn main() {
    let mut buf = [0u8; 128];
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
        // op 0: account_budget_bytes (25B)
        0 if n == 25 => {
            let mut out = 0u64;
            let rc = nyx_fv_account_budget_bytes(
                read_u64_le(&buf[1..9]),
                read_u64_le(&buf[9..17]),
                read_u64_le(&buf[17..25]),
                &mut out,
            );
            let _ = stdout.write_all(&[rc]);
            let _ = write_u64s(&mut stdout, &[out]);
        }
        // op 1: validate_solution_count (33B)
        1 if n == 33 => {
            let mut out = 0u64;
            let rc = nyx_fv_validate_solution_count(
                read_i64_le(&buf[1..9]),
                read_u64_le(&buf[9..17]),
                read_u64_le(&buf[17..25]),
                read_u64_le(&buf[25..33]),
                &mut out,
            );
            let _ = stdout.write_all(&[rc]);
            let _ = write_u64s(&mut stdout, &[out]);
        }
        // op 2: capped_solution_capacity (25B)
        2 if n == 25 => {
            let cap = nyx_fv_capped_solution_capacity(
                read_u64_le(&buf[1..9]),
                read_u64_le(&buf[9..17]),
                read_u64_le(&buf[17..25]),
            );
            let _ = write_u64s(&mut stdout, &[cap]);
        }
        // op 3: packed_5d_slice_bytes (57B)
        3 if n == 57 => {
            let mut out = [0u64; 2];
            let rc = nyx_fv_packed_5d_slice_bytes(
                read_u64_le(&buf[1..9]),
                read_u64_le(&buf[9..17]),
                read_u64_le(&buf[17..25]),
                read_u64_le(&buf[25..33]),
                read_u64_le(&buf[33..41]),
                read_u64_le(&buf[41..49]),
                read_u64_le(&buf[49..57]),
                &mut out,
            );
            let _ = stdout.write_all(&[rc]);
            let _ = write_u64s(&mut stdout, &out);
        }
        // op 4: packed_1d_slice_range (57B)
        4 if n == 57 => {
            let mut out = [0u64; 3];
            let rc = nyx_fv_packed_1d_slice_range(
                read_u64_le(&buf[1..9]),
                read_i64_le(&buf[9..17]),
                read_i64_le(&buf[17..25]),
                read_i64_le(&buf[25..33]),
                read_i64_le(&buf[33..41]),
                read_u64_le(&buf[41..49]),
                read_u64_le(&buf[49..57]),
                &mut out,
            );
            let _ = stdout.write_all(&[rc]);
            let _ = write_u64s(&mut stdout, &out);
        }
        // op 5: packed_shape_from_tail (41B)
        5 if n == 41 => {
            let mut dims = [0u64; 5];
            let mut needs = 0u8;
            let rc = nyx_fv_packed_shape_from_tail(
                read_u64_le(&buf[1..9]),
                read_i64_le(&buf[9..17]),
                read_i64_le(&buf[17..25]),
                read_i64_le(&buf[25..33]),
                read_i64_le(&buf[33..41]),
                &mut dims,
                &mut needs,
            );
            let _ = stdout.write_all(&[rc, needs]);
            let _ = write_u64s(&mut stdout, &dims);
        }
        // op 6: check_shape_budget (1 + 8 + 8 + 8 + 8*len B, up to 8 dims)
        6 if n >= 25 && (n - 25).is_multiple_of(8) => {
            let rank = (n - 25) / 8;
            let mut dims = [0u64; 8];
            let count = rank.min(8);
            for (i, d) in dims.iter_mut().take(count).enumerate() {
                let off = 25 + 8 * i;
                *d = read_u64_le(&buf[off..off + 8]);
            }
            let mut out = 0u64;
            let rc = unsafe {
                nyx_fv_check_shape_budget(
                    dims.as_ptr(),
                    count,
                    read_u64_le(&buf[1..9]),
                    read_u64_le(&buf[9..17]),
                    &mut out,
                )
            };
            let _ = stdout.write_all(&[rc]);
            let _ = write_u64s(&mut stdout, &[out]);
        }
        _ => std::process::exit(1),
    }
}
