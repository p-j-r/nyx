// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Whole-process AArch64 static CLI harness exercising `nyx-fv-curve3fp` over binary stdin/stdout.

use nyx_fv_curve3fp::{
    fv_bernstein_is_finite_pos_det, fv_bernstein_margin_f64, fv_bernstein_scalar_guard,
};
use std::io::{self, Read, Write};

fn read_f64_le(b: &[u8]) -> f64 {
    f64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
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
        // op 0: bernstein_is_finite_pos_det (9B) -> 1B
        0 if n == 9 => {
            let ok = fv_bernstein_is_finite_pos_det(read_f64_le(&buf[1..9]));
            let _ = stdout.write_all(&[ok]);
        }
        // op 1: bernstein_margin_f64 (9B) -> 8B
        1 if n == 9 => {
            let m = fv_bernstein_margin_f64(read_f64_le(&buf[1..9]));
            let _ = stdout.write_all(&m.to_le_bytes());
        }
        // op 2: bernstein_scalar_guard (33B) -> 1 + 8 B
        2 if n == 33 => {
            let mut lb = 0.0f64;
            let v = fv_bernstein_scalar_guard(
                read_f64_le(&buf[1..9]),
                read_f64_le(&buf[9..17]),
                read_f64_le(&buf[17..25]),
                read_f64_le(&buf[25..33]),
                &mut lb,
            );
            let _ = stdout.write_all(&[v]);
            let _ = stdout.write_all(&lb.to_le_bytes());
        }
        _ => std::process::exit(1),
    }
}
