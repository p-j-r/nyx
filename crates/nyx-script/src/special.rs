// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Built-in special mathematical functions exposed as `nyx.special` for `.nys` scripts (`AX-13`).
//!
//! Provides fast Rust implementations of spherical and cylindrical Bessel functions (`sph_jn`, `sph_yn`,
//! `sph_jn_all`, `sph_yn_all`, `bessel_j`, `bessel_y`) accepting either a scalar number or a sequence (`list`/`tuple`),
//! avoiding both Python loop timeouts and unnecessary `Limits::calls` charges on closed-form reference formulas.

use monty_types::unstable::{self, MontyNode};
use monty_types::{CallArgs, ExcType, MontyException, MontyObject};

/// Public function names exposed under `nyx.special`.
pub const FUNCTIONS: &[&str] = &[
    "sph_jn",
    "sph_yn",
    "sph_jn_all",
    "sph_yn_all",
    "bessel_j",
    "bessel_y",
];

const MAX_BESSEL_ORDER: usize = 10_000;
const MAX_BATCH_LEN: usize = 2_000_000;
use std::f64::consts::EULER_GAMMA;

#[inline]
fn sph_j0_j1(ax: f64) -> (f64, f64) {
    if ax < 1.0e-4 {
        let x2 = ax * ax;
        let j0 = 1.0 - x2 / 6.0 + (x2 * x2) / 120.0 - (x2 * x2 * x2) / 5040.0;
        let j1 = ax * (1.0 / 3.0 - x2 / 30.0 + (x2 * x2) / 840.0 - (x2 * x2 * x2) / 45360.0);
        (j0, j1)
    } else {
        let (s, c) = ax.sin_cos();
        let inv_x = 1.0 / ax;
        (s * inv_x, (s * inv_x - c) * inv_x)
    }
}

#[inline]
fn sph_y0_y1(ax: f64) -> (f64, f64) {
    if ax < 1.0e-4 {
        let x2 = ax * ax;
        let y0 = (-1.0 + 0.5 * x2 - (x2 * x2) / 24.0 + (x2 * x2 * x2) / 720.0) / ax;
        let y1 = -1.0 / x2 - 0.5 + x2 / 8.0 - (x2 * x2) / 144.0;
        (y0, y1)
    } else {
        let (s, c) = ax.sin_cos();
        let inv_x = 1.0 / ax;
        (-c * inv_x, -(c * inv_x + s) * inv_x)
    }
}

/// Evaluates spherical Bessel $j_n(x)$ to full `f64` accuracy using power series, upward recurrence ($|x| \ge n$),
/// or rescaled Miller backward recurrence ($0 < |x| < n$).
pub fn sph_jn(n: usize, x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    if x == 0.0 {
        return if n == 0 { 1.0 } else { 0.0 };
    }
    let neg = x < 0.0 && (n & 1) == 1;
    let ax = x.abs();

    if n >= 2 && (ax < 1.0e-4 || ax * ax < 1.0e-3 * (n as f64 + 1.5)) {
        let mut log_denom = 0.0_f64;
        for m in 0..=n {
            log_denom += ((2 * m + 1) as f64).ln();
        }
        let log_lead = (n as f64) * ax.ln() - log_denom;
        if log_lead < -745.0 {
            return 0.0;
        }
        let lead = log_lead.exp();
        let z = -0.5 * ax * ax;
        let mut term = 1.0_f64;
        let mut sum = 1.0_f64;
        for k in 1..=32 {
            term *= z / ((k as f64) * ((2 * n + 2 * k + 1) as f64));
            sum += term;
            if term.abs() <= 1.0e-17 * sum.abs() {
                break;
            }
        }
        let val = lead * sum;
        return if neg { -val } else { val };
    }

    let (j0, j1) = sph_j0_j1(ax);
    if n == 0 {
        return j0;
    }
    if n == 1 {
        return if neg { -j1 } else { j1 };
    }

    if ax >= n as f64 {
        let inv_x = 1.0 / ax;
        let mut prev2 = j0;
        let mut prev = j1;
        for k in 1..n {
            let next = ((2 * k + 1) as f64 * inv_x) * prev - prev2;
            prev2 = prev;
            prev = next;
        }
        return if neg { -prev } else { prev };
    }

    // Miller downward recurrence for 0 < |x| < n
    let m_top = n + (4.0 * ax.sqrt() + 36.0).ceil() as usize;
    let inv_x = 1.0 / ax;
    let mut f_next = 0.0_f64;
    let mut f_curr = 1.0e-100_f64;
    let mut saved_n = 0.0_f64;
    for k in (1..=m_top).rev() {
        if k == n {
            saved_n = f_curr;
        }
        let f_prev = ((2 * k + 1) as f64 * inv_x) * f_curr - f_next;
        f_next = f_curr;
        f_curr = f_prev;
        if f_curr.abs() > 1.0e100 {
            let inv = 1.0e-100;
            f_curr *= inv;
            f_next *= inv;
            saved_n *= inv;
        }
    }
    let scale = if j0.abs() >= j1.abs() {
        j0 / f_curr
    } else {
        j1 / f_next
    };
    let val = saved_n * scale;
    if neg {
        -val
    } else {
        val
    }
}

/// Evaluates `[j_0(x), j_1(x), ..., j_{n_max}(x)]`.
pub fn sph_jn_all(n_max: usize, x: f64) -> Vec<f64> {
    if !x.is_finite() {
        return vec![f64::NAN; n_max + 1];
    }
    if x == 0.0 {
        let mut out = vec![0.0; n_max + 1];
        out[0] = 1.0;
        return out;
    }
    let ax = x.abs();
    let mut out = Vec::with_capacity(n_max + 1);
    if n_max == 0 {
        out.push(sph_j0_j1(ax).0);
        return out;
    }
    if ax >= n_max as f64 {
        let (j0, j1) = sph_j0_j1(ax);
        out.push(j0);
        out.push(j1);
        let inv_x = 1.0 / ax;
        for k in 1..n_max {
            let next = ((2 * k + 1) as f64 * inv_x) * out[k] - out[k - 1];
            out.push(next);
        }
    } else {
        out.resize(n_max + 1, 0.0);
        let m_top = n_max + (4.0 * ax.sqrt() + 36.0).ceil() as usize;
        let inv_x = 1.0 / ax;
        let mut f_next = 0.0_f64;
        let mut f_curr = 1.0e-100_f64;
        for k in (1..=m_top).rev() {
            if k <= n_max {
                out[k] = f_curr;
            }
            let f_prev = ((2 * k + 1) as f64 * inv_x) * f_curr - f_next;
            f_next = f_curr;
            f_curr = f_prev;
            if f_curr.abs() > 1.0e100 {
                let inv = 1.0e-100;
                f_curr *= inv;
                f_next *= inv;
                for v in &mut out {
                    *v *= inv;
                }
            }
        }
        out[0] = f_curr;
        let (j0, j1) = sph_j0_j1(ax);
        let scale = if j0.abs() >= j1.abs() {
            j0 / out[0]
        } else {
            j1 / out[1]
        };
        for v in &mut out {
            *v *= scale;
        }
        // Underflow-safe fill for higher orders if Miller underflowed before scaling.
        if n_max >= 2 && ax * ax < 1.0e-3 * (n_max as f64 + 1.5) {
            for (k, v) in out.iter_mut().enumerate().skip(2) {
                if *v == 0.0 {
                    *v = sph_jn(k, ax);
                }
            }
        }
    }
    if x < 0.0 {
        for (k, v) in out.iter_mut().enumerate() {
            if (k & 1) == 1 {
                *v = -*v;
            }
        }
    }
    out
}

/// Evaluates spherical Neumann $y_n(x)$ (`x != 0`).
pub fn sph_yn(n: usize, x: f64) -> Result<f64, String> {
    if x == 0.0 {
        return Err("sph_yn: singularity at x = 0".to_string());
    }
    if !x.is_finite() {
        return Ok(f64::NAN);
    }
    let ax = x.abs();
    let (y0, y1) = sph_y0_y1(ax);
    let mut val = if n == 0 {
        y0
    } else if n == 1 {
        y1
    } else {
        let inv_x = 1.0 / ax;
        let mut prev2 = y0;
        let mut prev = y1;
        for k in 1..n {
            let next = ((2 * k + 1) as f64 * inv_x) * prev - prev2;
            prev2 = prev;
            prev = next;
        }
        prev
    };
    if x < 0.0 && (n & 1) == 0 {
        val = -val;
    }
    Ok(val)
}

/// Evaluates `[y_0(x), y_1(x), ..., y_{n_max}(x)]` (`x != 0`).
pub fn sph_yn_all(n_max: usize, x: f64) -> Result<Vec<f64>, String> {
    if x == 0.0 {
        return Err("sph_yn_all: singularity at x = 0".to_string());
    }
    if !x.is_finite() {
        return Ok(vec![f64::NAN; n_max + 1]);
    }
    let ax = x.abs();
    let (y0, y1) = sph_y0_y1(ax);
    let mut out = Vec::with_capacity(n_max + 1);
    out.push(y0);
    if n_max >= 1 {
        out.push(y1);
        let inv_x = 1.0 / ax;
        for k in 1..n_max {
            let next = ((2 * k + 1) as f64 * inv_x) * out[k] - out[k - 1];
            out.push(next);
        }
    }
    if x < 0.0 {
        for (k, v) in out.iter_mut().enumerate() {
            if (k & 1) == 0 {
                *v = -*v;
            }
        }
    }
    Ok(out)
}

fn hankel_asymp_jy(nu: usize, x: f64) -> (f64, f64) {
    let mu = 4.0 * (nu as f64) * (nu as f64);
    let chi = x - (0.5 * (nu as f64) + 0.25) * std::f64::consts::PI;
    let (s_chi, c_chi) = chi.sin_cos();
    let inv_8x = 1.0 / (8.0 * x);
    let mut p = 1.0_f64;
    let mut q = 0.0_f64;
    let mut num = 1.0_f64;
    let mut denom = 1.0_f64;
    let mut pow = 1.0_f64;
    for r in 1..=14 {
        let odd = (2 * r - 1) as f64;
        num *= mu - odd * odd;
        denom *= r as f64;
        pow *= inv_8x;
        let term = (num / denom) * pow;
        if r % 2 == 1 {
            let j = r / 2;
            if j % 2 == 0 {
                q += term;
            } else {
                q -= term;
            }
        } else {
            let j = r / 2;
            if j % 2 == 0 {
                p += term;
            } else {
                p -= term;
            }
        }
        if term.abs() < 1.0e-17 {
            break;
        }
    }
    let pre = (std::f64::consts::FRAC_2_PI / x).sqrt();
    let j_val = pre * (p * c_chi - q * s_chi);
    let y_val = pre * (p * s_chi + q * c_chi);
    (j_val, y_val)
}

/// Evaluates cylindrical Bessel $J_n(x)$ for integer `n >= 0`.
pub fn bessel_j(n: usize, x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    if x == 0.0 {
        return if n == 0 { 1.0 } else { 0.0 };
    }
    let neg = x < 0.0 && (n & 1) == 1;
    let ax = x.abs();

    if ax < 1.0e-4 * ((n + 1) as f64).sqrt() {
        let mut log_nf = 0.0_f64;
        for m in 1..=n {
            log_nf += (m as f64).ln();
        }
        let log_lead = (n as f64) * (0.5 * ax).ln() - log_nf;
        if log_lead < -745.0 {
            return 0.0;
        }
        let lead = log_lead.exp();
        let z = -0.25 * ax * ax;
        let mut term = 1.0_f64;
        let mut sum = 1.0_f64;
        for k in 1..=32 {
            term *= z / ((k as f64) * ((n + k) as f64));
            sum += term;
            if term.abs() <= 1.0e-17 * sum.abs() {
                break;
            }
        }
        let val = lead * sum;
        return if neg { -val } else { val };
    }

    if ax > 25.0 && ax > (n as f64) + 30.0 && n <= 32 {
        let j0 = hankel_asymp_jy(0, ax).0;
        if n == 0 {
            return j0;
        }
        let j1 = hankel_asymp_jy(1, ax).0;
        if n == 1 {
            return if neg { -j1 } else { j1 };
        }
        let inv_x = 1.0 / ax;
        let mut prev2 = j0;
        let mut prev = j1;
        for k in 1..n {
            let next = ((2 * k) as f64 * inv_x) * prev - prev2;
            prev2 = prev;
            prev = next;
        }
        return if neg { -prev } else { prev };
    }

    let bound = ax.max(n as f64);
    let m_top = (n + (4.5 * bound.sqrt() + 48.0).ceil() as usize + (ax.ceil() as usize)).max(60);
    let m_top = if m_top % 2 == 1 { m_top + 1 } else { m_top };
    let two_over_x = 2.0 / ax;
    let mut f_next = 0.0_f64;
    let mut f_curr = 1.0e-100_f64;
    let mut saved_n = 0.0_f64;
    let mut even_sum = 0.0_f64;

    for k in (1..=m_top).rev() {
        if k % 2 == 0 {
            even_sum += f_curr;
        }
        if k == n {
            saved_n = f_curr;
        }
        let f_prev = (k as f64 * two_over_x) * f_curr - f_next;
        f_next = f_curr;
        f_curr = f_prev;
        if f_curr.abs() > 1.0e100 {
            let inv = 1.0e-100;
            f_curr *= inv;
            f_next *= inv;
            even_sum *= inv;
            saved_n *= inv;
        }
    }
    if n == 0 {
        saved_n = f_curr;
    }
    let scale = 1.0 / (f_curr + 2.0 * even_sum);
    let val = saved_n * scale;
    if neg {
        -val
    } else {
        val
    }
}

/// Evaluates cylindrical Neumann $Y_n(x)$ for integer `n >= 0`, `x > 0`.
pub fn bessel_y(n: usize, x: f64) -> Result<f64, String> {
    if x <= 0.0 {
        return Err("bessel_y requires x > 0".to_string());
    }
    if !x.is_finite() {
        return Ok(f64::NAN);
    }

    let (y0, y1) = if x > 25.0 {
        (hankel_asymp_jy(0, x).1, hankel_asymp_jy(1, x).1)
    } else if x < 1.0e-4 {
        let log_half_x = (0.5 * x).ln() + EULER_GAMMA;
        let x2 = x * x;
        let j0 = 1.0 - 0.25 * x2;
        let j1 = 0.5 * x * (1.0 - 0.125 * x2);
        let y0 = std::f64::consts::FRAC_2_PI * (log_half_x * j0 + 0.25 * x2);
        let y1 = std::f64::consts::FRAC_2_PI * (log_half_x * j1 - 1.0 / x + 0.5 * x * (-0.5));
        (y0, y1)
    } else {
        // Simultaneous Miller recurrence + A&S 9.1.89 Neumann sum for Y_0 and differentiated form for Y_1.
        let m_top = 80 + (4.5 * x.sqrt()).ceil() as usize;
        let m_top = if m_top % 2 == 1 { m_top + 1 } else { m_top };
        let two_over_x = 2.0 / x;
        let mut f_next = 0.0_f64;
        let mut f_curr = 1.0e-100_f64;
        let mut even_norm = 0.0_f64;
        let mut j1_unscaled = 0.0_f64;
        let mut y0_tail = 0.0_f64;
        let mut y1_tail = 0.0_f64;
        // Store odd f_{2m+1} via one-step lookback: at k = 2m, f_curr = f_{2m}, f_next = f_{2m+1},
        // and we keep f_{2m-1} once generated in next step! Easier: record 0..=m_top unscaled values.
        let mut f = vec![0.0_f64; m_top + 1];
        for k in (1..=m_top).rev() {
            f[k] = f_curr;
            if k % 2 == 0 {
                even_norm += f_curr;
            }
            if k == 1 {
                j1_unscaled = f_curr;
            }
            let f_prev = (k as f64 * two_over_x) * f_curr - f_next;
            f_next = f_curr;
            f_curr = f_prev;
            if f_curr.abs() > 1.0e100 {
                let inv = 1.0e-100;
                f_curr *= inv;
                f_next *= inv;
                even_norm *= inv;
                j1_unscaled *= inv;
                for v in &mut f[k..] {
                    *v *= inv;
                }
            }
        }
        f[0] = f_curr;
        let scale = 1.0 / (f[0] + 2.0 * even_norm);
        let j0 = f[0] * scale;
        let j1 = j1_unscaled * scale;
        let mut m = 1usize;
        while 2 * m <= m_top {
            let sign = if m % 2 == 1 { 1.0 } else { -1.0 };
            let mf = m as f64;
            let j_even = f[2 * m] * scale;
            let j_prev_odd = f[2 * m - 1] * scale;
            let j_next_odd = if 2 * m < m_top {
                f[2 * m + 1] * scale
            } else {
                0.0
            };
            y0_tail += (sign / mf) * j_even;
            y1_tail += (sign / mf) * (j_prev_odd - j_next_odd);
            m += 1;
        }
        let log_term = (0.5 * x).ln() + EULER_GAMMA;
        let y0 = std::f64::consts::FRAC_2_PI * (log_term * j0 + 2.0 * y0_tail);
        let y1 = std::f64::consts::FRAC_2_PI * (log_term * j1 - j0 / x - y1_tail);
        (y0, y1)
    };

    if n == 0 {
        return Ok(y0);
    }
    if n == 1 {
        return Ok(y1);
    }
    let inv_x = 1.0 / x;
    let mut prev2 = y0;
    let mut prev = y1;
    for k in 1..n {
        let next = ((2 * k) as f64 * inv_x) * prev - prev2;
        prev2 = prev;
        prev = next;
    }
    Ok(prev)
}

fn extract_order(args: &CallArgs, kw_name: &str) -> Result<usize, String> {
    let raw = if let Some(v) = args.args().next() {
        v
    } else if let Some((_, v)) = args
        .kwargs()
        .find(|(k, _)| k.as_str() == Some(kw_name) || k.as_str() == Some("n"))
    {
        v
    } else {
        return Err(format!("missing integer order argument `{kw_name}`"));
    };
    let n_i64 = raw
        .as_int()
        .ok_or_else(|| format!("`{kw_name}` must be a non-negative integer"))?;
    if n_i64 < 0 || n_i64 as usize > MAX_BESSEL_ORDER {
        return Err(format!(
            "`{kw_name}` must be between 0 and {MAX_BESSEL_ORDER}, got {n_i64}"
        ));
    }
    Ok(n_i64 as usize)
}

fn extract_scalar_f64(obj: monty_types::ObjectRef<'_>) -> Result<f64, String> {
    match unstable::node(obj) {
        MontyNode::Float(f) => Ok(*f),
        MontyNode::Int(_) | MontyNode::BigInt(_) => obj
            .as_int()
            .map(|i| i as f64)
            .ok_or_else(|| "integer argument overflows float range".to_string()),
        _ => Err(format!("expected float or int, got {}", obj.type_name())),
    }
}

fn extract_x_arg<'a>(args: &'a CallArgs) -> Result<monty_types::ObjectRef<'a>, String> {
    if let Some(v) = args.args().nth(1) {
        return Ok(v);
    }
    if let Some((_, v)) = args.kwargs().find(|(k, _)| k.as_str() == Some("x")) {
        return Ok(v);
    }
    Err("missing argument `x`".to_string())
}

fn eval_scalar_or_batch<F>(args: &CallArgs, kw_order: &str, f: F) -> Result<MontyObject, String>
where
    F: Fn(usize, f64) -> Result<f64, String>,
{
    let n = extract_order(args, kw_order)?;
    let x_obj = extract_x_arg(args)?;
    match unstable::node(x_obj) {
        MontyNode::List(ids) | MontyNode::Tuple(ids) => {
            if ids.len() > MAX_BATCH_LEN {
                return Err(format!(
                    "batch sequence length {} exceeds limit ({MAX_BATCH_LEN})",
                    ids.len()
                ));
            }
            let mut out = Vec::with_capacity(ids.len());
            for &id in ids {
                let x = extract_scalar_f64(unstable::child(x_obj, id))?;
                out.push(MontyObject::float(f(n, x)?));
            }
            Ok(MontyObject::list(out))
        }
        _ => {
            let x = extract_scalar_f64(x_obj)?;
            Ok(MontyObject::float(f(n, x)?))
        }
    }
}

fn eval_all_scalar_or_batch<F>(args: &CallArgs, kw_order: &str, f: F) -> Result<MontyObject, String>
where
    F: Fn(usize, f64) -> Result<Vec<f64>, String>,
{
    let n_max = extract_order(args, kw_order)?;
    let x_obj = extract_x_arg(args)?;
    match unstable::node(x_obj) {
        MontyNode::List(ids) | MontyNode::Tuple(ids) => {
            if ids.len() > MAX_BATCH_LEN {
                return Err(format!(
                    "batch sequence length {} exceeds limit ({MAX_BATCH_LEN})",
                    ids.len()
                ));
            }
            let mut out = Vec::with_capacity(ids.len());
            for &id in ids {
                let x = extract_scalar_f64(unstable::child(x_obj, id))?;
                let row = f(n_max, x)?.into_iter().map(MontyObject::float);
                out.push(MontyObject::list(row));
            }
            Ok(MontyObject::list(out))
        }
        _ => {
            let x = extract_scalar_f64(x_obj)?;
            Ok(MontyObject::list(
                f(n_max, x)?.into_iter().map(MontyObject::float),
            ))
        }
    }
}

/// Evaluates a `nyx.special.<fn>` call directly on [`CallArgs`] without JSON round-trip overhead.
pub fn call_monty(name: &str, args: &CallArgs) -> Result<MontyObject, MontyException> {
    if args.args().len() + args.kwargs().len() > 2 {
        return Err(MontyException::new(
            ExcType::TypeError,
            Some(format!("nyx.special.{name}() takes at most 2 arguments")),
        ));
    }
    let res = match name {
        "sph_jn" => eval_scalar_or_batch(args, "n", |n, x| Ok(sph_jn(n, x))),
        "sph_yn" => eval_scalar_or_batch(args, "n", sph_yn),
        "sph_jn_all" => eval_all_scalar_or_batch(args, "n_max", |n, x| Ok(sph_jn_all(n, x))),
        "sph_yn_all" => eval_all_scalar_or_batch(args, "n_max", sph_yn_all),
        "bessel_j" => eval_scalar_or_batch(args, "n", |n, x| Ok(bessel_j(n, x))),
        "bessel_y" => eval_scalar_or_batch(args, "n", bessel_y),
        _ => Err(format!("unknown nyx.special function '{name}'")),
    };
    res.map_err(|msg| MontyException::new(ExcType::ValueError, Some(msg)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sph_jn_and_yn_match_closed_form_and_wronskian() {
        for x in [1.0e-6, 0.05, 0.7, std::f64::consts::PI, 5.5, 25.0] {
            let j0 = sph_jn(0, x);
            let j1 = sph_jn(1, x);
            let j2 = sph_jn(2, x);
            let y0 = sph_yn(0, x).unwrap();
            let y1 = sph_yn(1, x).unwrap();
            let y2 = sph_yn(2, x).unwrap();

            // Wronskian identity: j_n(x)*y_{n+1}(x) - j_{n+1}(x)*y_n(x) == -1 / x^2
            let w0 = j0 * y1 - j1 * y0;
            let expected = -1.0 / (x * x);
            assert!(
                (w0 / expected - 1.0).abs() < 1.0e-12,
                "x={x}, w0={w0}, exp={expected}"
            );
            let w1 = j1 * y2 - j2 * y1;
            assert!(
                (w1 / expected - 1.0).abs() < 1.0e-12,
                "x={x}, w1={w1}, exp={expected}"
            );

            // High-order Miller stability (x < n)
            let j10 = sph_jn(10, x);
            let y10 = sph_yn(10, x).unwrap();
            let j11 = sph_jn(11, x);
            let y11 = sph_yn(11, x).unwrap();
            if j10.abs() > 1.0e-30 {
                let w10 = j10 * y11 - j11 * y10;
                assert!((w10 / expected - 1.0).abs() < 1.0e-10, "x={x}, w10={w10}");
            }
        }
        // Negative x parity: j_n(-x) = (-1)^n j_n(x), y_n(-x) = (-1)^{n+1} y_n(x)
        assert!((sph_jn(2, -1.7) - sph_jn(2, 1.7)).abs() < 1.0e-15);
        assert!((sph_jn(3, -1.7) + sph_jn(3, 1.7)).abs() < 1.0e-15);
        assert!((sph_yn(2, -1.7).unwrap() + sph_yn(2, 1.7).unwrap()).abs() < 1.0e-14);
    }

    #[test]
    fn bessel_j_and_y_satisfy_wronskian_across_regimes() {
        for x in [1.0e-5, 0.25, 2.404_825_557_695_773, 10.0, 24.5, 40.0] {
            for n in [0usize, 1, 5, 12] {
                let jn = bessel_j(n, x);
                let jn1 = bessel_j(n + 1, x);
                let yn = bessel_y(n, x).unwrap();
                let yn1 = bessel_y(n + 1, x).unwrap();
                // J_n(x) Y_{n+1}(x) - J_{n+1}(x) Y_n(x) = -2 / (pi * x)
                let wronskian = jn * yn1 - jn1 * yn;
                let expected = -std::f64::consts::FRAC_2_PI / x;
                assert!(
                    (wronskian - expected).abs() <= 1.0e-11 * expected.abs().max(1.0),
                    "n={n}, x={x}: got {wronskian}, expected {expected}"
                );
            }
        }
        // First zero of J_0 at 2.4048255576957729
        assert!(bessel_j(0, 2.404_825_557_695_773).abs() < 1.0e-14);
        assert!(bessel_y(0, 0.0).is_err());
    }
}
