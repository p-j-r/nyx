// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-Rust Shewchuk adaptive exact floating-point expansion arithmetic and geometric predicates
//! (`orient2d`, `orient3d`, `incircle`, `insphere`, `tet_orient`, `in_circumsphere_sos`) with pure
//! IEEE-754 Dekker 27-bit splitting (no hardware FMA dependency) and power-of-2 exponent scaling
//! for extreme coordinate magnitudes.

const SPLITTER: f64 = 134_217_729.0; // 2^27 + 1
const EPSILON: f64 = f64::EPSILON * 0.5; // 2^-53
const RESULT_ERRBOUND: f64 = (3.0 + 8.0 * EPSILON) * EPSILON;
const CCW_ERRBOUND_A: f64 = (3.0 + 16.0 * EPSILON) * EPSILON;
const CCW_ERRBOUND_B: f64 = (2.0 + 12.0 * EPSILON) * EPSILON;
const CCW_ERRBOUND_C: f64 = (9.0 + 64.0 * EPSILON) * EPSILON * EPSILON;
const O3D_ERRBOUND_A: f64 = (7.0 + 56.0 * EPSILON) * EPSILON;
const O3D_ERRBOUND_B: f64 = (3.0 + 28.0 * EPSILON) * EPSILON;
const O3D_ERRBOUND_C: f64 = (26.0 + 288.0 * EPSILON) * EPSILON * EPSILON;
const ICC_ERRBOUND_A: f64 = (10.0 + 96.0 * EPSILON) * EPSILON;
const ICC_ERRBOUND_B: f64 = (4.0 + 48.0 * EPSILON) * EPSILON;
const ICC_ERRBOUND_C: f64 = (44.0 + 576.0 * EPSILON) * EPSILON * EPSILON;
const ISP_ERRBOUND_A: f64 = (16.0 + 224.0 * EPSILON) * EPSILON;
const ISP_ERRBOUND_B: f64 = (5.0 + 72.0 * EPSILON) * EPSILON;

/// Error-free transformation for addition: returns `(x, y)` with `x = fl(a + b)` and `x + y = a + b`.
#[inline]
pub fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bvirt = x - a;
    let avirt = x - bvirt;
    let bround = b - bvirt;
    let around = a - avirt;
    (x, around + bround)
}

/// Fast error-free transformation for addition when `|a| >= |b|`.
#[inline]
pub fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bvirt = x - a;
    let y = b - bvirt;
    (x, y)
}

/// Error-free transformation for subtraction: returns `(x, y)` with `x = fl(a - b)` and `x + y = a - b`.
#[inline]
pub fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let x = a - b;
    let bvirt = a - x;
    let avirt = x + bvirt;
    let bround = bvirt - b;
    let around = a - avirt;
    (x, around + bround)
}

#[inline]
fn two_diff_tail(a: f64, b: f64, x: f64) -> f64 {
    let bvirt = a - x;
    let avirt = x + bvirt;
    let bround = bvirt - b;
    let around = a - avirt;
    around + bround
}

/// Splits a normal IEEE-754 `f64` into `(hi, lo)` with at most 26 significant bits in `hi` via Dekker's 27-bit splitter.
#[inline]
pub fn split(a: f64) -> (f64, f64) {
    let c = SPLITTER * a;
    let abig = c - a;
    let ahi = c - abig;
    let alo = a - ahi;
    (ahi, alo)
}

#[inline]
fn two_prod_normal(a: f64, b: f64) -> (f64, f64) {
    let x = a * b;
    let (ahi, alo) = split(a);
    let (bhi, blo) = split(b);
    let err1 = x - (ahi * bhi);
    let err2 = err1 - (alo * bhi);
    let err3 = err2 - (ahi * blo);
    let y = (alo * blo) - err3;
    (x, y)
}

/// Extracts `(mantissa, exp2)` with `|mantissa| in [1, 2)` such that `x == mantissa * 2^exp2` bit-exact.
#[inline]
fn split_exp2(x: f64) -> (f64, i32) {
    let bits = x.to_bits();
    let sign = bits & (1u64 << 63);
    let exp = ((bits >> 52) & 0x7ff) as i32;
    if exp == 0 {
        let y = x * 18_014_398_509_481_984.0; // 2^54 brings any subnormal into normal range
        let ybits = y.to_bits();
        let yexp = ((ybits >> 52) & 0x7ff) as i32;
        let mant = f64::from_bits((ybits & 0x800f_ffff_ffff_ffff) | (1023u64 << 52));
        return (mant, yexp - 1023 - 54);
    }
    let mant = f64::from_bits(sign | (1023u64 << 52) | (bits & 0x000f_ffff_ffff_ffff));
    (mant, exp - 1023)
}

/// Exact power-of-2 scaling (`x * 2^exp`) without libm dependencies.
#[inline]
fn scale_pow2(mut x: f64, mut exp: i32) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    while exp > 1023 {
        x *= f64::from_bits(0x7fe0_0000_0000_0000); // 2^1023
        exp -= 1023;
    }
    while exp < -1022 {
        x *= f64::from_bits(0x0010_0000_0000_0000); // 2^-1022
        exp += 1022;
    }
    if exp != 0 {
        let factor = f64::from_bits(((1023 + exp) as u64) << 52);
        x *= factor;
    }
    x
}

/// Error-free transformation for multiplication using pure IEEE-754 Dekker 27-bit splitting:
/// returns `(x, y)` with `x = fl(a * b)` and `x + y = a * b`.
#[inline]
pub fn two_prod(a: f64, b: f64) -> (f64, f64) {
    if a == 0.0 || b == 0.0 || !a.is_finite() || !b.is_finite() {
        return (a * b, 0.0);
    }
    let aa = a.abs();
    let ba = b.abs();
    if aa <= 1e135 && ba <= 1e135 && aa >= 1e-135 && ba >= 1e-135 {
        return two_prod_normal(a, b);
    }
    let (ma, ea) = split_exp2(a);
    let (mb, eb) = split_exp2(b);
    let (px, py) = two_prod_normal(ma, mb);
    let e = ea + eb;
    (scale_pow2(px, e), scale_pow2(py, e))
}

/// Zero-allocation helper for `grow_expansion`: writes the zero-eliminated sum `e + b` into `out`
/// (`out.len() >= e.len() + 1`) and returns the number of elements written.
pub fn grow_expansion_slice(e: &[f64], b: f64, out: &mut [f64]) -> usize {
    assert!(out.len() > e.len(), "grow_expansion_slice output buffer too small");
    let mut q = b;
    let mut idx = 0usize;
    for &ei in e {
        if ei == 0.0 {
            continue;
        }
        let (sum, h) = two_sum(q, ei);
        q = sum;
        if h != 0.0 {
            out[idx] = h;
            idx += 1;
        }
    }
    if q != 0.0 {
        out[idx] = q;
        idx += 1;
    }
    idx
}

/// Adds a scalar `b` to a non-overlapping expansion `e` (ordered by increasing magnitude), suppressing zeros.
pub fn grow_expansion(e: &[f64], b: f64) -> Vec<f64> {
    let mut out = vec![0.0; e.len() + 1];
    let len = grow_expansion_slice(e, b, &mut out);
    out.truncate(len);
    out
}

/// Zero-allocation helper for `scale_expansion`: writes `e * b` into `out` (`out.len() >= 2 * e.len()`).
pub fn scale_expansion_slice(e: &[f64], b: f64, out: &mut [f64]) -> usize {
    assert!(out.len() >= 2 * e.len(), "scale_expansion_slice output buffer too small");
    if b == 0.0 || e.is_empty() {
        return 0;
    }
    let mut first = true;
    let mut q = 0.0;
    let mut idx = 0usize;
    for &ei in e {
        if ei == 0.0 {
            continue;
        }
        if first {
            let (prod, hh) = two_prod(ei, b);
            q = prod;
            if hh != 0.0 {
                out[idx] = hh;
                idx += 1;
            }
            first = false;
        } else {
            let (t1, t0) = two_prod(ei, b);
            let (sum, h1) = two_sum(q, t0);
            if h1 != 0.0 {
                out[idx] = h1;
                idx += 1;
            }
            let (new_q, h2) = two_sum(t1, sum);
            if h2 != 0.0 {
                out[idx] = h2;
                idx += 1;
            }
            q = new_q;
        }
    }
    if !first && q != 0.0 {
        out[idx] = q;
        idx += 1;
    }
    idx
}

/// Multiplies a non-overlapping expansion `e` by a scalar `b`, suppressing zeros.
pub fn scale_expansion(e: &[f64], b: f64) -> Vec<f64> {
    if b == 0.0 || e.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0.0; 2 * e.len()];
    let len = scale_expansion_slice(e, b, &mut out);
    out.truncate(len);
    out
}

/// Zero-allocation helper for `expansion_sum`: merges non-overlapping expansions `e` and `f`
/// into `out` (`out.len() >= e.len() + f.len()`), suppressing zeros.
pub fn expansion_sum_slice(e: &[f64], f: &[f64], out: &mut [f64]) -> usize {
    assert!(out.len() >= e.len() + f.len(), "expansion_sum_slice output buffer too small");
    let mut i = 0usize;
    let mut j = 0usize;
    while i < e.len() && e[i] == 0.0 {
        i += 1;
    }
    while j < f.len() && f[j] == 0.0 {
        j += 1;
    }
    let next = |i: &mut usize, j: &mut usize| -> Option<f64> {
        while *i < e.len() && e[*i] == 0.0 {
            *i += 1;
        }
        while *j < f.len() && f[*j] == 0.0 {
            *j += 1;
        }
        match (*i < e.len(), *j < f.len()) {
            (false, false) => None,
            (true, false) => {
                let v = e[*i];
                *i += 1;
                Some(v)
            }
            (false, true) => {
                let v = f[*j];
                *j += 1;
                Some(v)
            }
            (true, true) => {
                if e[*i].abs() <= f[*j].abs() {
                    let v = e[*i];
                    *i += 1;
                    Some(v)
                } else {
                    let v = f[*j];
                    *j += 1;
                    Some(v)
                }
            }
        }
    };

    let Some(mut q) = next(&mut i, &mut j) else {
        return 0;
    };
    let mut idx = 0usize;
    while let Some(v) = next(&mut i, &mut j) {
        let (new_q, h) = two_sum(q, v);
        q = new_q;
        if h != 0.0 {
            out[idx] = h;
            idx += 1;
        }
    }
    if q != 0.0 {
        out[idx] = q;
        idx += 1;
    }
    idx
}

/// Sums two non-overlapping expansions `e` and `f` (ordered by increasing magnitude), suppressing zeros.
pub fn expansion_sum(e: &[f64], f: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; e.len() + f.len()];
    let len = expansion_sum_slice(e, f, &mut out);
    out.truncate(len);
    out
}

/// Compresses a non-overlapping expansion `e` into `out` (`out.len() >= e.len()`) in place via Shewchuk's `Compress`.
fn compress_slice(e: &[f64], out: &mut [f64]) -> usize {
    let mut tmp = [0.0; 512];
    let mut n = 0usize;
    for &x in e {
        if x != 0.0 && n < tmp.len() {
            tmp[n] = x;
            n += 1;
        }
    }
    if n == 0 {
        return 0;
    }
    if n == 1 {
        out[0] = tmp[0];
        return 1;
    }
    let mut bottom = n - 1;
    let mut q = tmp[n - 1];
    for i in (0..n - 1).rev() {
        let (new_q, small) = two_sum(q, tmp[i]);
        if small != 0.0 {
            tmp[bottom] = new_q;
            bottom -= 1;
            q = small;
        } else {
            q = new_q;
        }
    }
    tmp[bottom] = q;

    let mut top = 0usize;
    let mut q2 = tmp[bottom];
    for &hi in &tmp[bottom + 1..n] {
        let (new_q, small) = two_sum(hi, q2);
        if small != 0.0 {
            out[top] = small;
            top += 1;
        }
        q2 = new_q;
    }
    if q2 != 0.0 {
        out[top] = q2;
        top += 1;
    }
    top
}

/// Returns the exact negation `-e` of an expansion `e`.
pub fn expansion_neg(e: &[f64]) -> Vec<f64> {
    e.iter().map(|&x| -x).collect()
}

/// Returns the exact difference expansion `e - f`, compressed when large.
pub fn expansion_sub(e: &[f64], f: &[f64]) -> Vec<f64> {
    let nf = expansion_neg(f);
    let sum = expansion_sum(e, &nf);
    if sum.len() > 8 {
        compress_expansion(&sum)
    } else {
        sum
    }
}

/// Compresses an expansion via Shewchuk's `Compress` (Theorem 23) so the top component
/// carries the exact sign and the sum is accurate to 1 ULP.
pub fn compress_expansion(e: &[f64]) -> Vec<f64> {
    let mut work: Vec<f64> = e.iter().copied().filter(|&x| x != 0.0).collect();
    if work.len() <= 1 {
        return work;
    }
    let n = work.len();
    let mut bottom = n - 1;
    let mut q = work[n - 1];
    for i in (0..n - 1).rev() {
        let (new_q, small) = two_sum(q, work[i]);
        if small != 0.0 {
            work[bottom] = new_q;
            bottom -= 1;
            q = small;
        } else {
            q = new_q;
        }
    }
    work[bottom] = q;

    let mut top = 0usize;
    let mut q2 = work[bottom];
    for i in (bottom + 1)..n {
        let (new_q, small) = two_sum(work[i], q2);
        if small != 0.0 {
            work[top] = small;
            top += 1;
        }
        q2 = new_q;
    }
    if q2 != 0.0 {
        work[top] = q2;
        top += 1;
    }
    work.truncate(top);
    work
}

/// Multiplies two non-overlapping expansions `e` and `f` exactly.
pub fn expansion_mul(e: &[f64], f: &[f64]) -> Vec<f64> {
    if e.is_empty() || f.is_empty() {
        return Vec::new();
    }
    let (long, short) = if e.len() >= f.len() { (e, f) } else { (f, e) };
    let mut acc = Vec::new();
    for &b in short {
        if b == 0.0 {
            continue;
        }
        let term = scale_expansion(long, b);
        acc = expansion_sum(&acc, &term);
        if acc.len() > 8 {
            acc = compress_expansion(&acc);
        }
    }
    acc
}

/// Exact two-term expansion for `a - b` (zeros omitted).
pub fn diff_exp(a: f64, b: f64) -> Vec<f64> {
    let (hi, lo) = two_diff(a, b);
    let mut v = Vec::with_capacity(2);
    if lo != 0.0 {
        v.push(lo);
    }
    if hi != 0.0 {
        v.push(hi);
    }
    v
}

/// Exact expansion for 2x2 determinant `a * d - b * c`.
pub fn det2_exp(a: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> Vec<f64> {
    let ad = expansion_mul(a, d);
    let bc = expansion_mul(b, c);
    expansion_sub(&ad, &bc)
}

/// Returns a 1-ULP-accurate `f64` estimate of an expansion `e` (ordered from smallest to largest magnitude).
#[inline]
pub fn estimate(e: &[f64]) -> f64 {
    let mut q = 0.0;
    for &x in e {
        q += x;
    }
    q
}

/// Evaluates the exact sign-preserving `f64` value of an expansion (strictly `0.0` iff the exact sum is zero).
pub fn expansion_estimate(e: &[f64]) -> f64 {
    let c = compress_expansion(e);
    if c.is_empty() {
        return 0.0;
    }
    let s: f64 = c.iter().sum();
    if s == 0.0 {
        *c.last().unwrap()
    } else {
        s
    }
}

#[inline]
fn two_one_diff(a1: f64, a0: f64, b: f64) -> (f64, f64, f64) {
    let (i, x0) = two_diff(a0, b);
    let (x2, x1) = two_sum(a1, i);
    (x2, x1, x0)
}

#[inline]
fn two_two_diff(a1: f64, a0: f64, b1: f64, b0: f64) -> [f64; 4] {
    let (j, r0, x0) = two_one_diff(a1, a0, b0);
    let (x3, x2, x1) = two_one_diff(j, r0, b1);
    [x0, x1, x2, x3]
}

#[inline]
fn two_one_sum(a1: f64, a0: f64, b: f64) -> (f64, f64, f64) {
    let (i, x0) = two_sum(a0, b);
    let (x2, x1) = two_sum(a1, i);
    (x2, x1, x0)
}

#[inline]
fn two_two_sum(a1: f64, a0: f64, b1: f64, b0: f64) -> [f64; 4] {
    let (j, r0, x0) = two_one_sum(a1, a0, b0);
    let (x3, x2, x1) = two_one_sum(j, r0, b1);
    [x0, x1, x2, x3]
}

fn two_by_two_prod(a: (f64, f64), b: (f64, f64), out: &mut [f64; 8]) -> usize {
    let (p01, p00) = two_prod(a.0, b.0);
    let (p11, p10) = two_prod(a.0, b.1);
    let (p21, p20) = two_prod(a.1, b.0);
    let (p31, p30) = two_prod(a.1, b.1);
    let s01 = two_two_sum(p01, p00, p11, p10);
    let s23 = two_two_sum(p21, p20, p31, p30);
    expansion_sum_slice(&s01, &s23, out)
}

fn det2_exact(ax: (f64, f64), ay: (f64, f64), bx: (f64, f64), by: (f64, f64), out: &mut [f64; 16]) -> usize {
    let mut p = [0.0; 8];
    let np = two_by_two_prod(ax, by, &mut p);
    let mut q = [0.0; 8];
    let nq = two_by_two_prod(ay, bx, &mut q);
    for v in &mut q[..nq] {
        *v = -*v;
    }
    expansion_sum_slice(&p[..np], &q[..nq], out)
}

fn scale_and_sum_two(e: &[f64], s: (f64, f64), out: &mut [f64; 64]) -> usize {
    let mut e0 = [0.0; 32];
    let n0 = scale_expansion_slice(e, s.0, &mut e0);
    let mut e1 = [0.0; 32];
    let n1 = scale_expansion_slice(e, s.1, &mut e1);
    expansion_sum_slice(&e0[..n0], &e1[..n1], out)
}

fn coord_bounds(vals: &[f64]) -> (f64, f64) {
    let mut max_abs = 0.0_f64;
    let mut min_nz = f64::INFINITY;
    for &v in vals {
        let a = v.abs();
        if a > max_abs {
            max_abs = a;
        }
        if a > 0.0 && a < min_nz {
            min_nz = a;
        }
    }
    (max_abs, min_nz)
}

fn compute_scale_shift(max_abs: f64, min_nz: f64) -> i32 {
    if max_abs == 0.0 || !max_abs.is_finite() {
        return 0;
    }
    let (_, emax) = split_exp2(max_abs);
    let shift = -emax;
    if min_nz.is_finite() && min_nz > 0.0 {
        let (_, emin) = split_exp2(min_nz);
        shift.max(-900 - emin)
    } else {
        shift
    }
}

fn unscale_result(res: f64, shift: i32, degree: i32) -> f64 {
    if res == 0.0 || shift == 0 {
        return res;
    }
    let back = scale_pow2(res, -degree * shift);
    if back != 0.0 && back.is_finite() && back.abs() >= f64::MIN_POSITIVE {
        back
    } else {
        res
    }
}

fn orient2d_adapt(pa: [f64; 2], pb: [f64; 2], pc: [f64; 2], detsum: f64) -> f64 {
    let acx = pa[0] - pc[0];
    let bcx = pb[0] - pc[0];
    let acy = pa[1] - pc[1];
    let bcy = pb[1] - pc[1];

    let (detleft, detlefttail) = two_prod(acx, bcy);
    let (detright, detrighttail) = two_prod(acy, bcx);
    let b = two_two_diff(detleft, detlefttail, detright, detrighttail);
    let mut det = estimate(&b);
    let errbound_b = CCW_ERRBOUND_B * detsum;
    if det >= errbound_b || -det >= errbound_b {
        return det;
    }

    let acxtail = two_diff_tail(pa[0], pc[0], acx);
    let bcxtail = two_diff_tail(pb[0], pc[0], bcx);
    let acytail = two_diff_tail(pa[1], pc[1], acy);
    let bcytail = two_diff_tail(pb[1], pc[1], bcy);
    if acxtail == 0.0 && acytail == 0.0 && bcxtail == 0.0 && bcytail == 0.0 {
        return det;
    }

    let errbound_c = CCW_ERRBOUND_C * detsum + RESULT_ERRBOUND * det.abs();
    det += (acx * bcytail + bcy * acxtail) - (acy * bcxtail + bcx * acytail);
    if det >= errbound_c || -det >= errbound_c {
        return det;
    }

    let (s1, s0) = two_prod(acxtail, bcy);
    let (t1, t0) = two_prod(acytail, bcx);
    let u = two_two_diff(s1, s0, t1, t0);
    let mut c1 = [0.0; 8];
    let n1 = expansion_sum_slice(&b, &u, &mut c1);

    let (s1, s0) = two_prod(acx, bcytail);
    let (t1, t0) = two_prod(acy, bcxtail);
    let u = two_two_diff(s1, s0, t1, t0);
    let mut c2 = [0.0; 12];
    let n2 = expansion_sum_slice(&c1[..n1], &u, &mut c2);

    let (s1, s0) = two_prod(acxtail, bcytail);
    let (t1, t0) = two_prod(acytail, bcxtail);
    let u = two_two_diff(s1, s0, t1, t0);
    let mut d = [0.0; 16];
    let nd = expansion_sum_slice(&c2[..n2], &u, &mut d);
    estimate(&d[..nd])
}

/// Exact adaptive 2D orientation predicate:
/// - `> 0.0` iff `(a, b, c)` is counter-clockwise
/// - `< 0.0` iff `(a, b, c)` is clockwise
/// - `0.0` iff `a, b, c` are collinear.
pub fn orient2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    let acx = a[0] - c[0];
    let bcx = b[0] - c[0];
    let acy = a[1] - c[1];
    let bcy = b[1] - c[1];
    let detleft = acx * bcy;
    let detright = acy * bcx;
    let det = detleft - detright;

    let safe = det.is_finite()
        && detleft.abs() < 1e290
        && detright.abs() < 1e290
        && (detleft == 0.0 || detleft.abs() >= 1e-290)
        && (detright == 0.0 || detright.abs() >= 1e-290)
        && (detleft != 0.0 || acx == 0.0 || bcy == 0.0)
        && (detright != 0.0 || acy == 0.0 || bcx == 0.0);
    if safe {
        let detsum = if detleft > 0.0 {
            if detright <= 0.0 {
                return det;
            } else {
                detleft + detright
            }
        } else if detleft < 0.0 {
            if detright >= 0.0 {
                return det;
            } else {
                -detleft - detright
            }
        } else {
            return det;
        };
        let errbound = CCW_ERRBOUND_A * detsum;
        if det >= errbound || -det >= errbound {
            return det;
        }
        return orient2d_adapt(a, b, c, detsum);
    }

    let (max_abs, min_nz) = coord_bounds(&[a[0], a[1], b[0], b[1], c[0], c[1]]);
    if max_abs == 0.0 {
        return 0.0;
    }
    let shift = compute_scale_shift(max_abs, min_nz);
    let sa = [scale_pow2(a[0], shift), scale_pow2(a[1], shift)];
    let sb = [scale_pow2(b[0], shift), scale_pow2(b[1], shift)];
    let sc = [scale_pow2(c[0], shift), scale_pow2(c[1], shift)];
    let detsum = ((sa[0] - sc[0]) * (sb[1] - sc[1])).abs() + ((sa[1] - sc[1]) * (sb[0] - sc[0])).abs();
    let res = orient2d_adapt(sa, sb, sc, detsum);
    unscale_result(res, shift, 2)
}

fn compress_and_estimate(e: &[f64]) -> f64 {
    if e.len() > 1152 {
        return expansion_estimate(e);
    }
    let mut work = [0.0; 1152];
    let mut n = 0usize;
    for &x in e {
        if x != 0.0 {
            work[n] = x;
            n += 1;
        }
    }
    if n == 0 {
        return 0.0;
    }
    if n == 1 {
        return work[0];
    }
    let mut bottom = n - 1;
    let mut q = work[n - 1];
    for i in (0..n - 1).rev() {
        let (new_q, small) = two_sum(q, work[i]);
        if small != 0.0 {
            work[bottom] = new_q;
            bottom -= 1;
            q = small;
        } else {
            q = new_q;
        }
    }
    work[bottom] = q;
    let mut top = 0usize;
    let mut q2 = work[bottom];
    for i in (bottom + 1)..n {
        let (new_q, small) = two_sum(work[i], q2);
        if small != 0.0 {
            work[top] = small;
            top += 1;
        }
        q2 = new_q;
    }
    if q2 != 0.0 {
        work[top] = q2;
        top += 1;
    }
    if top == 0 {
        return 0.0;
    }
    let s: f64 = work[..top].iter().sum();
    if s == 0.0 {
        work[top - 1]
    } else {
        s
    }
}

fn orient3d_exact_core(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3]) -> f64 {
    let adx = two_diff(pa[0], pd[0]);
    let ady = two_diff(pa[1], pd[1]);
    let adz = two_diff(pa[2], pd[2]);
    let bdx = two_diff(pb[0], pd[0]);
    let bdy = two_diff(pb[1], pd[1]);
    let bdz = two_diff(pb[2], pd[2]);
    let cdx = two_diff(pc[0], pd[0]);
    let cdy = two_diff(pc[1], pd[1]);
    let cdz = two_diff(pc[2], pd[2]);

    let mut bc = [0.0; 16];
    let nbc = det2_exact(bdx, bdy, cdx, cdy, &mut bc);
    let mut ca = [0.0; 16];
    let nca = det2_exact(cdx, cdy, adx, ady, &mut ca);
    let mut ab = [0.0; 16];
    let nab = det2_exact(adx, ady, bdx, bdy, &mut ab);

    let mut adet = [0.0; 64];
    let nadet = scale_and_sum_two(&bc[..nbc], adz, &mut adet);
    let mut bdet = [0.0; 64];
    let nbdet = scale_and_sum_two(&ca[..nca], bdz, &mut bdet);
    let mut cdet = [0.0; 64];
    let ncdet = scale_and_sum_two(&ab[..nab], cdz, &mut cdet);

    let mut abdet = [0.0; 128];
    let nabdet = expansion_sum_slice(&adet[..nadet], &bdet[..nbdet], &mut abdet);
    let mut fin = [0.0; 192];
    let nfin = expansion_sum_slice(&abdet[..nabdet], &cdet[..ncdet], &mut fin);
    compress_and_estimate(&fin[..nfin])
}

/// Exact expansion-arithmetic `orient3d(pa, pb, pc, pd)` (zero rounding error, with exponent scaling).
pub fn orient3d_exact(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3]) -> f64 {
    let (max_abs, min_nz) =
        coord_bounds(&[pa[0], pa[1], pa[2], pb[0], pb[1], pb[2], pc[0], pc[1], pc[2], pd[0], pd[1], pd[2]]);
    if max_abs == 0.0 {
        return 0.0;
    }
    if max_abs <= 1e85 && min_nz >= 1e-85 {
        return orient3d_exact_core(pa, pb, pc, pd);
    }
    let shift = compute_scale_shift(max_abs, min_nz);
    let sa = [scale_pow2(pa[0], shift), scale_pow2(pa[1], shift), scale_pow2(pa[2], shift)];
    let sb = [scale_pow2(pb[0], shift), scale_pow2(pb[1], shift), scale_pow2(pb[2], shift)];
    let sc = [scale_pow2(pc[0], shift), scale_pow2(pc[1], shift), scale_pow2(pc[2], shift)];
    let sd = [scale_pow2(pd[0], shift), scale_pow2(pd[1], shift), scale_pow2(pd[2], shift)];
    let res = orient3d_exact_core(sa, sb, sc, sd);
    unscale_result(res, shift, 3)
}

fn orient3d_adapt(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3], permanent: f64) -> f64 {
    let adx = pa[0] - pd[0];
    let bdx = pb[0] - pd[0];
    let cdx = pc[0] - pd[0];
    let ady = pa[1] - pd[1];
    let bdy = pb[1] - pd[1];
    let cdy = pc[1] - pd[1];
    let adz = pa[2] - pd[2];
    let bdz = pb[2] - pd[2];
    let cdz = pc[2] - pd[2];

    let (bdxcdy1, bdxcdy0) = two_prod(bdx, cdy);
    let (cdxbdy1, cdxbdy0) = two_prod(cdx, bdy);
    let bc = two_two_diff(bdxcdy1, bdxcdy0, cdxbdy1, cdxbdy0);
    let mut adet = [0.0; 8];
    let nadet = scale_expansion_slice(&bc, adz, &mut adet);

    let (cdxady1, cdxady0) = two_prod(cdx, ady);
    let (adxcdy1, adxcdy0) = two_prod(adx, cdy);
    let ca = two_two_diff(cdxady1, cdxady0, adxcdy1, adxcdy0);
    let mut bdet = [0.0; 8];
    let nbdet = scale_expansion_slice(&ca, bdz, &mut bdet);

    let (adxbdy1, adxbdy0) = two_prod(adx, bdy);
    let (bdxady1, bdxady0) = two_prod(bdx, ady);
    let ab = two_two_diff(adxbdy1, adxbdy0, bdxady1, bdxady0);
    let mut cdet = [0.0; 8];
    let ncdet = scale_expansion_slice(&ab, cdz, &mut cdet);

    let mut abdet = [0.0; 16];
    let nabdet = expansion_sum_slice(&adet[..nadet], &bdet[..nbdet], &mut abdet);
    let mut fin = [0.0; 24];
    let nfin = expansion_sum_slice(&abdet[..nabdet], &cdet[..ncdet], &mut fin);

    let mut det = estimate(&fin[..nfin]);
    let errbound_b = O3D_ERRBOUND_B * permanent;
    if permanent > 0.0 && permanent.is_finite() && (det > errbound_b || -det > errbound_b) {
        return det;
    }

    let adxtail = two_diff_tail(pa[0], pd[0], adx);
    let bdxtail = two_diff_tail(pb[0], pd[0], bdx);
    let cdxtail = two_diff_tail(pc[0], pd[0], cdx);
    let adytail = two_diff_tail(pa[1], pd[1], ady);
    let bdytail = two_diff_tail(pb[1], pd[1], bdy);
    let cdytail = two_diff_tail(pc[1], pd[1], cdy);
    let adztail = two_diff_tail(pa[2], pd[2], adz);
    let bdztail = two_diff_tail(pb[2], pd[2], bdz);
    let cdztail = two_diff_tail(pc[2], pd[2], cdz);

    if adxtail == 0.0
        && bdxtail == 0.0
        && cdxtail == 0.0
        && adytail == 0.0
        && bdytail == 0.0
        && cdytail == 0.0
        && adztail == 0.0
        && bdztail == 0.0
        && cdztail == 0.0
    {
        return compress_and_estimate(&fin[..nfin]);
    }

    let errbound_c = O3D_ERRBOUND_C * permanent + RESULT_ERRBOUND * det.abs();
    det += (adz * ((bdx * cdytail + cdy * bdxtail) - (bdy * cdxtail + cdx * bdytail))
        + adztail * (bdx * cdy - bdy * cdx))
        + (bdz * ((cdx * adytail + ady * cdxtail) - (cdy * adxtail + adx * cdytail))
            + bdztail * (cdx * ady - cdy * adx))
        + (cdz * ((adx * bdytail + bdy * adxtail) - (ady * bdxtail + bdx * adytail))
            + cdztail * (adx * bdy - ady * bdx));
    if permanent > 0.0 && permanent.is_finite() && (det > errbound_c || -det > errbound_c) {
        return det;
    }

    orient3d_exact_core(pa, pb, pc, pd)
}

/// Exact adaptive 3D orientation predicate (`det[(a-d); (b-d); (c-d)]`):
/// - `> 0.0` iff `d` lies strictly below the oriented plane `(a, b, c)` seen from above so `(a, b, c)` is CCW
/// - `< 0.0` iff `d` lies strictly above that plane
/// - `0.0` iff `a, b, c, d` are coplanar.
pub fn orient3d(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let adx = a[0] - d[0];
    let bdx = b[0] - d[0];
    let cdx = c[0] - d[0];
    let ady = a[1] - d[1];
    let bdy = b[1] - d[1];
    let cdy = c[1] - d[1];
    let adz = a[2] - d[2];
    let bdz = b[2] - d[2];
    let cdz = c[2] - d[2];

    let bdxcdy = bdx * cdy;
    let cdxbdy = cdx * bdy;
    let cdxady = cdx * ady;
    let adxcdy = adx * cdy;
    let adxbdy = adx * bdy;
    let bdxady = bdx * ady;

    let det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * adz.abs()
        + (cdxady.abs() + adxcdy.abs()) * bdz.abs()
        + (adxbdy.abs() + bdxady.abs()) * cdz.abs();

    let (max_abs, min_nz) = coord_bounds(&[a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], d[0], d[1], d[2]]);
    if max_abs == 0.0 {
        return 0.0;
    }

    let safe_range = max_abs <= 1e85 && min_nz >= 1e-85;
    if safe_range && det.is_finite() && permanent.is_finite() && det.abs() >= 1e-260 {
        let errbound = O3D_ERRBOUND_A * permanent;
        if det > errbound || -det > errbound {
            return det;
        }
        return orient3d_adapt(a, b, c, d, permanent);
    }

    if safe_range {
        return orient3d_adapt(a, b, c, d, permanent);
    }

    let shift = compute_scale_shift(max_abs, min_nz);
    let sa = [scale_pow2(a[0], shift), scale_pow2(a[1], shift), scale_pow2(a[2], shift)];
    let sb = [scale_pow2(b[0], shift), scale_pow2(b[1], shift), scale_pow2(b[2], shift)];
    let sc = [scale_pow2(c[0], shift), scale_pow2(c[1], shift), scale_pow2(c[2], shift)];
    let sd = [scale_pow2(d[0], shift), scale_pow2(d[1], shift), scale_pow2(d[2], shift)];

    let adx = sa[0] - sd[0];
    let bdx = sb[0] - sd[0];
    let cdx = sc[0] - sd[0];
    let ady = sa[1] - sd[1];
    let bdy = sb[1] - sd[1];
    let cdy = sc[1] - sd[1];
    let adz = sa[2] - sd[2];
    let bdz = sb[2] - sd[2];
    let cdz = sc[2] - sd[2];
    let perm_s = ((bdx * cdy).abs() + (cdx * bdy).abs()) * adz.abs()
        + ((cdx * ady).abs() + (adx * cdy).abs()) * bdz.abs()
        + ((adx * bdy).abs() + (bdx * ady).abs()) * cdz.abs();
    let res = orient3d_adapt(sa, sb, sc, sd, perm_s);
    unscale_result(res, shift, 3)
}

fn mul_expansions(e: &[f64], f: &[f64], out: &mut [f64; 512]) -> usize {
    let mut acc = [0.0; 512];
    let mut n_acc = 0usize;
    let mut tmp_prod = [0.0; 64];
    let mut tmp_sum = [0.0; 512];
    for &fi in f {
        if fi == 0.0 {
            continue;
        }
        let n_p = scale_expansion_slice(e, fi, &mut tmp_prod);
        if n_acc + n_p > 448 {
            let mut comp = [0.0; 512];
            let n_c = compress_slice(&acc[..n_acc], &mut comp);
            acc[..n_c].copy_from_slice(&comp[..n_c]);
            n_acc = n_c;
        }
        let n_s = expansion_sum_slice(&acc[..n_acc], &tmp_prod[..n_p], &mut tmp_sum);
        acc[..n_s].copy_from_slice(&tmp_sum[..n_s]);
        n_acc = n_s;
    }
    compress_slice(&acc[..n_acc], out)
}

fn lift_sq_exact(dx: (f64, f64), dy: (f64, f64), out: &mut [f64; 16]) -> usize {
    let mut xx = [0.0; 8];
    let nxx = two_by_two_prod(dx, dx, &mut xx);
    let mut yy = [0.0; 8];
    let nyy = two_by_two_prod(dy, dy, &mut yy);
    expansion_sum_slice(&xx[..nxx], &yy[..nyy], out)
}

fn incircle_exact(pa: [f64; 2], pb: [f64; 2], pc: [f64; 2], pd: [f64; 2]) -> f64 {
    let adx = two_diff(pa[0], pd[0]);
    let ady = two_diff(pa[1], pd[1]);
    let bdx = two_diff(pb[0], pd[0]);
    let bdy = two_diff(pb[1], pd[1]);
    let cdx = two_diff(pc[0], pd[0]);
    let cdy = two_diff(pc[1], pd[1]);

    let mut bc_raw = [0.0; 16];
    let nbc_r = det2_exact(bdx, bdy, cdx, cdy, &mut bc_raw);
    let mut bc = [0.0; 16];
    let nbc = compress_slice(&bc_raw[..nbc_r], &mut bc);

    let mut ca_raw = [0.0; 16];
    let nca_r = det2_exact(cdx, cdy, adx, ady, &mut ca_raw);
    let mut ca = [0.0; 16];
    let nca = compress_slice(&ca_raw[..nca_r], &mut ca);

    let mut ab_raw = [0.0; 16];
    let nab_r = det2_exact(adx, ady, bdx, bdy, &mut ab_raw);
    let mut ab = [0.0; 16];
    let nab = compress_slice(&ab_raw[..nab_r], &mut ab);

    let mut alift = [0.0; 16];
    let nal = lift_sq_exact(adx, ady, &mut alift);
    let mut blift = [0.0; 16];
    let nbl = lift_sq_exact(bdx, bdy, &mut blift);
    let mut clift = [0.0; 16];
    let ncl = lift_sq_exact(cdx, cdy, &mut clift);

    let mut adet = [0.0; 512];
    let nadet = mul_expansions(&bc[..nbc], &alift[..nal], &mut adet);
    let mut bdet = [0.0; 512];
    let nbdet = mul_expansions(&ca[..nca], &blift[..nbl], &mut bdet);
    let mut cdet = [0.0; 512];
    let ncdet = mul_expansions(&ab[..nab], &clift[..ncl], &mut cdet);

    let mut abdet = [0.0; 1024];
    let nabdet = expansion_sum_slice(&adet[..nadet], &bdet[..nbdet], &mut abdet);
    let mut fin = [0.0; 1536];
    let nfin = expansion_sum_slice(&abdet[..nabdet], &cdet[..ncdet], &mut fin);
    estimate(&fin[..nfin])
}

fn incircle_adapt(pa: [f64; 2], pb: [f64; 2], pc: [f64; 2], pd: [f64; 2], permanent: f64) -> f64 {
    let adx = pa[0] - pd[0];
    let bdx = pb[0] - pd[0];
    let cdx = pc[0] - pd[0];
    let ady = pa[1] - pd[1];
    let bdy = pb[1] - pd[1];
    let cdy = pc[1] - pd[1];

    let (bdxcdy1, bdxcdy0) = two_prod(bdx, cdy);
    let (cdxbdy1, cdxbdy0) = two_prod(cdx, bdy);
    let bc = two_two_diff(bdxcdy1, bdxcdy0, cdxbdy1, cdxbdy0);

    let mut axbc = [0.0; 8];
    let naxbc = scale_expansion_slice(&bc, adx, &mut axbc);
    let mut axxbc = [0.0; 16];
    let naxxbc = scale_expansion_slice(&axbc[..naxbc], adx, &mut axxbc);
    let mut aybc = [0.0; 8];
    let naybc = scale_expansion_slice(&bc, ady, &mut aybc);
    let mut ayybc = [0.0; 16];
    let nayybc = scale_expansion_slice(&aybc[..naybc], ady, &mut ayybc);
    let mut adet = [0.0; 32];
    let nadet = expansion_sum_slice(&axxbc[..naxxbc], &ayybc[..nayybc], &mut adet);

    let (cdxady1, cdxady0) = two_prod(cdx, ady);
    let (adxcdy1, adxcdy0) = two_prod(adx, cdy);
    let ca = two_two_diff(cdxady1, cdxady0, adxcdy1, adxcdy0);

    let mut bxca = [0.0; 8];
    let nbxca = scale_expansion_slice(&ca, bdx, &mut bxca);
    let mut bxxca = [0.0; 16];
    let nbxxca = scale_expansion_slice(&bxca[..nbxca], bdx, &mut bxxca);
    let mut byca = [0.0; 8];
    let nbyca = scale_expansion_slice(&ca, bdy, &mut byca);
    let mut byyca = [0.0; 16];
    let nbyyca = scale_expansion_slice(&byca[..nbyca], bdy, &mut byyca);
    let mut bdet = [0.0; 32];
    let nbdet = expansion_sum_slice(&bxxca[..nbxxca], &byyca[..nbyyca], &mut bdet);

    let (adxbdy1, adxbdy0) = two_prod(adx, bdy);
    let (bdxady1, bdxady0) = two_prod(bdx, ady);
    let ab = two_two_diff(adxbdy1, adxbdy0, bdxady1, bdxady0);

    let mut cxab = [0.0; 8];
    let ncxab = scale_expansion_slice(&ab, cdx, &mut cxab);
    let mut cxxab = [0.0; 16];
    let ncxxab = scale_expansion_slice(&cxab[..ncxab], cdx, &mut cxxab);
    let mut cyab = [0.0; 8];
    let ncyab = scale_expansion_slice(&ab, cdy, &mut cyab);
    let mut cyyab = [0.0; 16];
    let ncyyab = scale_expansion_slice(&cyab[..ncyab], cdy, &mut cyyab);
    let mut cdet = [0.0; 32];
    let ncdet = expansion_sum_slice(&cxxab[..ncxxab], &cyyab[..ncyyab], &mut cdet);

    let mut abdet = [0.0; 64];
    let nabdet = expansion_sum_slice(&adet[..nadet], &bdet[..nbdet], &mut abdet);
    let mut fin = [0.0; 96];
    let nfin = expansion_sum_slice(&abdet[..nabdet], &cdet[..ncdet], &mut fin);

    let mut det = estimate(&fin[..nfin]);
    let errbound_b = ICC_ERRBOUND_B * permanent;
    if det >= errbound_b || -det >= errbound_b {
        return det;
    }

    let adxtail = two_diff_tail(pa[0], pd[0], adx);
    let adytail = two_diff_tail(pa[1], pd[1], ady);
    let bdxtail = two_diff_tail(pb[0], pd[0], bdx);
    let bdytail = two_diff_tail(pb[1], pd[1], bdy);
    let cdxtail = two_diff_tail(pc[0], pd[0], cdx);
    let cdytail = two_diff_tail(pc[1], pd[1], cdy);
    if adxtail == 0.0 && bdxtail == 0.0 && cdxtail == 0.0 && adytail == 0.0 && bdytail == 0.0 && cdytail == 0.0 {
        return det;
    }

    let errbound_c = ICC_ERRBOUND_C * permanent + RESULT_ERRBOUND * det.abs();
    det += ((adx * adx + ady * ady) * ((bdx * cdytail + cdy * bdxtail) - (bdy * cdxtail + cdx * bdytail))
        + 2.0 * (adx * adxtail + ady * adytail) * (bdx * cdy - bdy * cdx))
        + ((bdx * bdx + bdy * bdy) * ((cdx * adytail + ady * cdxtail) - (cdy * adxtail + adx * cdytail))
            + 2.0 * (bdx * bdxtail + bdy * bdytail) * (cdx * ady - cdy * adx))
        + ((cdx * cdx + cdy * cdy) * ((adx * bdytail + bdy * adxtail) - (ady * bdxtail + bdx * adytail))
            + 2.0 * (cdx * cdxtail + cdy * cdytail) * (adx * bdy - ady * bdx));
    if det >= errbound_c || -det >= errbound_c {
        return det;
    }

    incircle_exact(pa, pb, pc, pd)
}

/// Exact adaptive 2D incircle predicate:
/// - `> 0.0` iff `d` lies strictly inside the oriented CCW circle through `(a, b, c)`
/// - `< 0.0` iff `d` lies strictly outside it
/// - `0.0` iff `a, b, c, d` are cocircular (or collinear).
pub fn incircle(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    let adx = a[0] - d[0];
    let bdx = b[0] - d[0];
    let cdx = c[0] - d[0];
    let ady = a[1] - d[1];
    let bdy = b[1] - d[1];
    let cdy = c[1] - d[1];

    let bdxcdy = bdx * cdy;
    let cdxbdy = cdx * bdy;
    let alift = adx * adx + ady * ady;

    let cdxady = cdx * ady;
    let adxcdy = adx * cdy;
    let blift = bdx * bdx + bdy * bdy;

    let adxbdy = adx * bdy;
    let bdxady = bdx * ady;
    let clift = cdx * cdx + cdy * cdy;

    let det = alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);
    let permanent = (bdxcdy.abs() + cdxbdy.abs()) * alift
        + (cdxady.abs() + adxcdy.abs()) * blift
        + (adxbdy.abs() + bdxady.abs()) * clift;

    let (max_abs, min_nz) = coord_bounds(&[a[0], a[1], b[0], b[1], c[0], c[1], d[0], d[1]]);
    if max_abs == 0.0 {
        return 0.0;
    }

    let safe_range = max_abs <= 1e65 && min_nz >= 1e-65;
    if safe_range && det.is_finite() && permanent.is_finite() && det.abs() >= 1e-250 {
        let errbound = ICC_ERRBOUND_A * permanent;
        if det > errbound || -det > errbound {
            return det;
        }
        return incircle_adapt(a, b, c, d, permanent);
    }

    if safe_range {
        return incircle_adapt(a, b, c, d, permanent);
    }

    let shift = compute_scale_shift(max_abs, min_nz);
    let sa = [scale_pow2(a[0], shift), scale_pow2(a[1], shift)];
    let sb = [scale_pow2(b[0], shift), scale_pow2(b[1], shift)];
    let sc = [scale_pow2(c[0], shift), scale_pow2(c[1], shift)];
    let sd = [scale_pow2(d[0], shift), scale_pow2(d[1], shift)];

    let adx = sa[0] - sd[0];
    let bdx = sb[0] - sd[0];
    let cdx = sc[0] - sd[0];
    let ady = sa[1] - sd[1];
    let bdy = sb[1] - sd[1];
    let cdy = sc[1] - sd[1];
    let perm_s = ((bdx * cdy).abs() + (cdx * bdy).abs()) * (adx * adx + ady * ady)
        + ((cdx * ady).abs() + (adx * cdy).abs()) * (bdx * bdx + bdy * bdy)
        + ((adx * bdy).abs() + (bdx * ady).abs()) * (cdx * cdx + cdy * cdy);
    let res = incircle_adapt(sa, sb, sc, sd, perm_s);
    unscale_result(res, shift, 4)
}

/// Signed right-handed volume measure `det(v1 - v0, v2 - v0, v3 - v0) = orient3d(v1, v2, v3, v0) = -orient3d(v0, v1, v2, v3)`.
#[inline]
pub fn tet_orient(v0: [f64; 3], v1: [f64; 3], v2: [f64; 3], v3: [f64; 3]) -> f64 {
    orient3d(v1, v2, v3, v0)
}

fn insphere_exact_core(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3], pe: [f64; 3]) -> f64 {
    let aex = diff_exp(pa[0], pe[0]);
    let bex = diff_exp(pb[0], pe[0]);
    let cex = diff_exp(pc[0], pe[0]);
    let dex = diff_exp(pd[0], pe[0]);

    let aey = diff_exp(pa[1], pe[1]);
    let bey = diff_exp(pb[1], pe[1]);
    let cey = diff_exp(pc[1], pe[1]);
    let dey = diff_exp(pd[1], pe[1]);

    let aez = diff_exp(pa[2], pe[2]);
    let bez = diff_exp(pb[2], pe[2]);
    let cez = diff_exp(pc[2], pe[2]);
    let dez = diff_exp(pd[2], pe[2]);

    let ab = det2_exp(&aex, &aey, &bex, &bey);
    let bc = det2_exp(&bex, &bey, &cex, &cey);
    let cd = det2_exp(&cex, &cey, &dex, &dey);
    let da = det2_exp(&dex, &dey, &aex, &aey);
    let ac = det2_exp(&aex, &aey, &cex, &cey);
    let bd = det2_exp(&bex, &bey, &dex, &dey);

    let abc =
        expansion_sum(&expansion_sub(&expansion_mul(&aez, &bc), &expansion_mul(&bez, &ac)), &expansion_mul(&cez, &ab));
    let bcd =
        expansion_sum(&expansion_sub(&expansion_mul(&bez, &cd), &expansion_mul(&cez, &bd)), &expansion_mul(&dez, &bc));
    let cda =
        expansion_sum(&expansion_sum(&expansion_mul(&cez, &da), &expansion_mul(&dez, &ac)), &expansion_mul(&aez, &cd));
    let dab =
        expansion_sum(&expansion_sum(&expansion_mul(&dez, &ab), &expansion_mul(&aez, &bd)), &expansion_mul(&bez, &da));

    let lift = |dx: &[f64], dy: &[f64], dz: &[f64]| -> Vec<f64> {
        let sxy = expansion_sum(&expansion_mul(dx, dx), &expansion_mul(dy, dy));
        expansion_sum(&sxy, &expansion_mul(dz, dz))
    };
    let alift = lift(&aex, &aey, &aez);
    let blift = lift(&bex, &bey, &bez);
    let clift = lift(&cex, &cey, &cez);
    let dlift = lift(&dex, &dey, &dez);

    let term1 = expansion_sub(&expansion_mul(&dlift, &abc), &expansion_mul(&clift, &dab));
    let term2 = expansion_sub(&expansion_mul(&blift, &cda), &expansion_mul(&alift, &bcd));
    let det = expansion_sum(&term1, &term2);
    expansion_estimate(&det)
}

/// Exact expansion-arithmetic `insphere(pa, pb, pc, pd, pe)` (zero rounding error, with exponent scaling).
pub fn insphere_exact(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3], pe: [f64; 3]) -> f64 {
    let (max_abs, min_nz) = coord_bounds(&[
        pa[0], pa[1], pa[2], pb[0], pb[1], pb[2], pc[0], pc[1], pc[2], pd[0], pd[1], pd[2], pe[0], pe[1], pe[2],
    ]);
    if max_abs == 0.0 {
        return 0.0;
    }
    if max_abs <= 1e55 && min_nz >= 1e-55 {
        return insphere_exact_core(pa, pb, pc, pd, pe);
    }
    let shift = compute_scale_shift(max_abs, min_nz);
    let sa = [scale_pow2(pa[0], shift), scale_pow2(pa[1], shift), scale_pow2(pa[2], shift)];
    let sb = [scale_pow2(pb[0], shift), scale_pow2(pb[1], shift), scale_pow2(pb[2], shift)];
    let sc = [scale_pow2(pc[0], shift), scale_pow2(pc[1], shift), scale_pow2(pc[2], shift)];
    let sd = [scale_pow2(pd[0], shift), scale_pow2(pd[1], shift), scale_pow2(pd[2], shift)];
    let se = [scale_pow2(pe[0], shift), scale_pow2(pe[1], shift), scale_pow2(pe[2], shift)];
    let res = insphere_exact_core(sa, sb, sc, sd, se);
    unscale_result(res, shift, 5)
}

#[allow(clippy::too_many_arguments)]
fn det3_z_adapt(
    xy0: &[f64; 4],
    z0: f64,
    xy1: &[f64; 4],
    z1: f64,
    xy2: &[f64; 4],
    z2: f64,
    out: &mut [f64; 24],
) -> usize {
    let mut t0 = [0.0; 8];
    let n0 = scale_expansion_slice(xy0, z0, &mut t0);
    let mut t1 = [0.0; 8];
    let n1 = scale_expansion_slice(xy1, z1, &mut t1);
    let mut t2 = [0.0; 8];
    let n2 = scale_expansion_slice(xy2, z2, &mut t2);
    let mut s01 = [0.0; 16];
    let n01 = expansion_sum_slice(&t0[..n0], &t1[..n1], &mut s01);
    expansion_sum_slice(&s01[..n01], &t2[..n2], out)
}

fn lift_scale_3d(e: &[f64], dx: f64, dy: f64, dz: f64, negate: bool, out: &mut [f64; 288]) -> usize {
    let mut tmp = [0.0; 48];
    let nx = scale_expansion_slice(e, dx, &mut tmp);
    let mut xx = [0.0; 96];
    let nxx = scale_expansion_slice(&tmp[..nx], dx, &mut xx);

    let ny = scale_expansion_slice(e, dy, &mut tmp);
    let mut yy = [0.0; 96];
    let nyy = scale_expansion_slice(&tmp[..ny], dy, &mut yy);

    let nz = scale_expansion_slice(e, dz, &mut tmp);
    let mut zz = [0.0; 96];
    let nzz = scale_expansion_slice(&tmp[..nz], dz, &mut zz);

    let mut xy = [0.0; 192];
    let nxy = expansion_sum_slice(&xx[..nxx], &yy[..nyy], &mut xy);
    let n = expansion_sum_slice(&xy[..nxy], &zz[..nzz], out);
    if negate {
        for v in &mut out[..n] {
            *v = -*v;
        }
    }
    n
}

fn insphere_adapt(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3], pe: [f64; 3], permanent: f64) -> f64 {
    let aex = pa[0] - pe[0];
    let bex = pb[0] - pe[0];
    let cex = pc[0] - pe[0];
    let dex = pd[0] - pe[0];
    let aey = pa[1] - pe[1];
    let bey = pb[1] - pe[1];
    let cey = pc[1] - pe[1];
    let dey = pd[1] - pe[1];
    let aez = pa[2] - pe[2];
    let bez = pb[2] - pe[2];
    let cez = pc[2] - pe[2];
    let dez = pd[2] - pe[2];

    let (aexbey1, aexbey0) = two_prod(aex, bey);
    let (bexaey1, bexaey0) = two_prod(bex, aey);
    let ab = two_two_diff(aexbey1, aexbey0, bexaey1, bexaey0);

    let (bexcey1, bexcey0) = two_prod(bex, cey);
    let (cexbey1, cexbey0) = two_prod(cex, bey);
    let bc = two_two_diff(bexcey1, bexcey0, cexbey1, cexbey0);

    let (cexdey1, cexdey0) = two_prod(cex, dey);
    let (dexcey1, dexcey0) = two_prod(dex, cey);
    let cd = two_two_diff(cexdey1, cexdey0, dexcey1, dexcey0);

    let (dexaey1, dexaey0) = two_prod(dex, aey);
    let (aexdey1, aexdey0) = two_prod(aex, dey);
    let da = two_two_diff(dexaey1, dexaey0, aexdey1, aexdey0);

    let (aexcey1, aexcey0) = two_prod(aex, cey);
    let (cexaey1, cexaey0) = two_prod(cex, aey);
    let ac = two_two_diff(aexcey1, aexcey0, cexaey1, cexaey0);

    let (bexdey1, bexdey0) = two_prod(bex, dey);
    let (dexbey1, dexbey0) = two_prod(dex, bey);
    let bd = two_two_diff(bexdey1, bexdey0, dexbey1, dexbey0);

    let mut abc = [0.0; 24];
    let nabc = det3_z_adapt(&bc, aez, &ac, -bez, &ab, cez, &mut abc);
    let mut bcd = [0.0; 24];
    let nbcd = det3_z_adapt(&cd, bez, &bd, -cez, &bc, dez, &mut bcd);
    let mut cda = [0.0; 24];
    let ncda = det3_z_adapt(&da, cez, &ac, dez, &cd, aez, &mut cda);
    let mut dab = [0.0; 24];
    let ndab = det3_z_adapt(&ab, dez, &bd, aez, &da, bez, &mut dab);

    let mut adet = [0.0; 288];
    let nadet = lift_scale_3d(&bcd[..nbcd], aex, aey, aez, true, &mut adet);
    let mut bdet = [0.0; 288];
    let nbdet = lift_scale_3d(&cda[..ncda], bex, bey, bez, false, &mut bdet);
    let mut cdet = [0.0; 288];
    let ncdet = lift_scale_3d(&dab[..ndab], cex, cey, cez, true, &mut cdet);
    let mut ddet = [0.0; 288];
    let nddet = lift_scale_3d(&abc[..nabc], dex, dey, dez, false, &mut ddet);

    let mut ab_det = [0.0; 576];
    let nab_det = expansion_sum_slice(&adet[..nadet], &bdet[..nbdet], &mut ab_det);
    let mut cd_det = [0.0; 576];
    let ncd_det = expansion_sum_slice(&cdet[..ncdet], &ddet[..nddet], &mut cd_det);
    let mut fin = [0.0; 1152];
    let nfin = expansion_sum_slice(&ab_det[..nab_det], &cd_det[..ncd_det], &mut fin);

    let det = estimate(&fin[..nfin]);
    let errbound_b = ISP_ERRBOUND_B * permanent;
    if permanent > 0.0 && permanent.is_finite() && (det > errbound_b || -det > errbound_b) {
        return det;
    }

    let aextail = two_diff_tail(pa[0], pe[0], aex);
    let aeytail = two_diff_tail(pa[1], pe[1], aey);
    let aeztail = two_diff_tail(pa[2], pe[2], aez);
    let bextail = two_diff_tail(pb[0], pe[0], bex);
    let beytail = two_diff_tail(pb[1], pe[1], bey);
    let beztail = two_diff_tail(pb[2], pe[2], bez);
    let cextail = two_diff_tail(pc[0], pe[0], cex);
    let ceytail = two_diff_tail(pc[1], pe[1], cey);
    let ceztail = two_diff_tail(pc[2], pe[2], cez);
    let dextail = two_diff_tail(pd[0], pe[0], dex);
    let deytail = two_diff_tail(pd[1], pe[1], dey);
    let deztail = two_diff_tail(pd[2], pe[2], dez);

    if aextail == 0.0
        && aeytail == 0.0
        && aeztail == 0.0
        && bextail == 0.0
        && beytail == 0.0
        && beztail == 0.0
        && cextail == 0.0
        && ceytail == 0.0
        && ceztail == 0.0
        && dextail == 0.0
        && deytail == 0.0
        && deztail == 0.0
    {
        return compress_and_estimate(&fin[..nfin]);
    }

    insphere_exact_core(pa, pb, pc, pd, pe)
}

/// Adaptive-precision exact Shewchuk (1997) `insphere(pa, pb, pc, pd, pe)`.
///
/// Computes the exact sign of:
/// ```text
/// det [ pa - pe, ||pa - pe||^2 ]
///     [ pb - pe, ||pb - pe||^2 ]
///     [ pc - pe, ||pc - pe||^2 ]
///     [ pd - pe, ||pd - pe||^2 ]
/// ```
/// For a right-handed tet `(v0, v1, v2, v3)` (`tet_orient(v0, v1, v2, v3) > 0`, i.e., `orient3d < 0`),
/// `pe` lies strictly INSIDE the circumsphere iff `insphere(v0, v1, v2, v3, pe) < 0.0`.
pub fn insphere(pa: [f64; 3], pb: [f64; 3], pc: [f64; 3], pd: [f64; 3], pe: [f64; 3]) -> f64 {
    let aex = pa[0] - pe[0];
    let bex = pb[0] - pe[0];
    let cex = pc[0] - pe[0];
    let dex = pd[0] - pe[0];
    let aey = pa[1] - pe[1];
    let bey = pb[1] - pe[1];
    let cey = pc[1] - pe[1];
    let dey = pd[1] - pe[1];
    let aez = pa[2] - pe[2];
    let bez = pb[2] - pe[2];
    let cez = pc[2] - pe[2];
    let dez = pd[2] - pe[2];

    let aexbey = aex * bey;
    let bexaey = bex * aey;
    let ab = aexbey - bexaey;
    let bexcey = bex * cey;
    let cexbey = cex * bey;
    let bc = bexcey - cexbey;
    let cexdey = cex * dey;
    let dexcey = dex * cey;
    let cd = cexdey - dexcey;
    let dexaey = dex * aey;
    let aexdey = aex * dey;
    let da = dexaey - aexdey;

    let aexcey = aex * cey;
    let cexaey = cex * aey;
    let ac = aexcey - cexaey;
    let bexdey = bex * dey;
    let dexbey = dex * bey;
    let bd = bexdey - dexbey;

    let abc = aez * bc - bez * ac + cez * ab;
    let bcd = bez * cd - cez * bd + dez * bc;
    let cda = cez * da + dez * ac + aez * cd;
    let dab = dez * ab + aez * bd + bez * da;

    let alift = aex * aex + aey * aey + aez * aez;
    let blift = bex * bex + bey * bey + bez * bez;
    let clift = cex * cex + cey * cey + cez * cez;
    let dlift = dex * dex + dey * dey + dez * dez;

    let det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd);

    let aezplus = aez.abs();
    let bezplus = bez.abs();
    let cezplus = cez.abs();
    let dezplus = dez.abs();
    let aexbeyplus = aexbey.abs();
    let bexaeyplus = bexaey.abs();
    let bexceyplus = bexcey.abs();
    let cexbeyplus = cexbey.abs();
    let cexdeyplus = cexdey.abs();
    let dexceyplus = dexcey.abs();
    let dexaeyplus = dexaey.abs();
    let aexdeyplus = aexdey.abs();
    let aexceyplus = aexcey.abs();
    let cexaeyplus = cexaey.abs();
    let bexdeyplus = bexdey.abs();
    let dexbeyplus = dexbey.abs();

    let permanent = ((cexdeyplus + dexceyplus) * bezplus
        + (dexbeyplus + bexdeyplus) * cezplus
        + (bexceyplus + cexbeyplus) * dezplus)
        * alift
        + ((dexaeyplus + aexdeyplus) * cezplus
            + (aexceyplus + cexaeyplus) * dezplus
            + (cexdeyplus + dexceyplus) * aezplus)
            * blift
        + ((aexbeyplus + bexaeyplus) * dezplus
            + (bexdeyplus + dexbeyplus) * aezplus
            + (dexaeyplus + aexdeyplus) * bezplus)
            * clift
        + ((bexceyplus + cexbeyplus) * aezplus
            + (cexaeyplus + aexceyplus) * bezplus
            + (aexbeyplus + bexaeyplus) * cezplus)
            * dlift;

    let (max_abs, min_nz) = coord_bounds(&[
        pa[0], pa[1], pa[2], pb[0], pb[1], pb[2], pc[0], pc[1], pc[2], pd[0], pd[1], pd[2], pe[0], pe[1], pe[2],
    ]);
    if max_abs == 0.0 {
        return 0.0;
    }

    let safe_range = max_abs <= 1e55 && min_nz >= 1e-55;
    if safe_range && det.is_finite() && permanent.is_finite() && det.abs() >= 1e-250 {
        let errbound = ISP_ERRBOUND_A * permanent;
        if det > errbound || -det > errbound {
            return det;
        }
        return insphere_adapt(pa, pb, pc, pd, pe, permanent);
    }

    if safe_range {
        return insphere_adapt(pa, pb, pc, pd, pe, permanent);
    }

    let shift = compute_scale_shift(max_abs, min_nz);
    let sa = [scale_pow2(pa[0], shift), scale_pow2(pa[1], shift), scale_pow2(pa[2], shift)];
    let sb = [scale_pow2(pb[0], shift), scale_pow2(pb[1], shift), scale_pow2(pb[2], shift)];
    let sc = [scale_pow2(pc[0], shift), scale_pow2(pc[1], shift), scale_pow2(pc[2], shift)];
    let sd = [scale_pow2(pd[0], shift), scale_pow2(pd[1], shift), scale_pow2(pd[2], shift)];
    let se = [scale_pow2(pe[0], shift), scale_pow2(pe[1], shift), scale_pow2(pe[2], shift)];

    let aex = sa[0] - se[0];
    let bex = sb[0] - se[0];
    let cex = sc[0] - se[0];
    let dex = sd[0] - se[0];
    let aey = sa[1] - se[1];
    let bey = sb[1] - se[1];
    let cey = sc[1] - se[1];
    let dey = sd[1] - se[1];
    let aez = sa[2] - se[2];
    let bez = sb[2] - se[2];
    let cez = sc[2] - se[2];
    let dez = sd[2] - se[2];
    let alift_s = aex * aex + aey * aey + aez * aez;
    let blift_s = bex * bex + bey * bey + bez * bez;
    let clift_s = cex * cex + cey * cey + cez * cez;
    let dlift_s = dex * dex + dey * dey + dez * dez;
    let perm_s = (((cex * dey).abs() + (dex * cey).abs()) * bez.abs()
        + ((dex * bey).abs() + (bex * dey).abs()) * cez.abs()
        + ((bex * cey).abs() + (cex * bey).abs()) * dez.abs())
        * alift_s
        + (((dex * aey).abs() + (aex * dey).abs()) * cez.abs()
            + ((aex * cey).abs() + (cex * aey).abs()) * dez.abs()
            + ((cex * dey).abs() + (dex * cey).abs()) * aez.abs())
            * blift_s
        + (((aex * bey).abs() + (bex * aey).abs()) * dez.abs()
            + ((bex * dey).abs() + (dex * bey).abs()) * aez.abs()
            + ((dex * aey).abs() + (aex * dey).abs()) * bez.abs())
            * clift_s
        + (((bex * cey).abs() + (cex * bey).abs()) * aez.abs()
            + ((cex * aey).abs() + (aex * cey).abs()) * bez.abs()
            + ((aex * bey).abs() + (bex * aey).abs()) * cez.abs())
            * dlift_s;

    let res = insphere_adapt(sa, sb, sc, sd, se, perm_s);
    unscale_result(res, shift, 5)
}

/// Deterministic Simulation of Simplicity (Edelsbrunner–Mücke) tie-breaking for `insphere` on a
/// positively oriented tetrahedron `(v0, v1, v2, v3)` (`tet_orient > 0`).
///
/// Returns `true` iff vertex `vp` lies inside the symbolically perturbed circumsphere of `tet`.
/// Because the perturbation depends solely on the global vertex indices, all tetrahedra make
/// globally consistent decisions on cospherical configurations (cubes, grids, cylinders).
pub fn in_circumsphere_sos(pts: &[[f64; 3]], tet: [u32; 4], vp: u32) -> bool {
    let val = insphere(
        pts[tet[0] as usize],
        pts[tet[1] as usize],
        pts[tet[2] as usize],
        pts[tet[3] as usize],
        pts[vp as usize],
    );
    if val != 0.0 {
        return val < 0.0;
    }
    let mut arr = [tet[0], tet[1], tet[2], tet[3], vp];
    let mut swaps = 0usize;
    for i in 1..5 {
        let mut j = i;
        while j > 0 && arr[j - 1] > arr[j] {
            arr.swap(j - 1, j);
            swaps += 1;
            j -= 1;
        }
    }
    let perm_sign = if swaps.is_multiple_of(2) { 1.0 } else { -1.0 };
    for drop_k in 0..5 {
        let mut q = [[0.0f64; 3]; 4];
        let mut m = 0usize;
        for (idx, &vid) in arr.iter().enumerate() {
            if idx != drop_k {
                q[m] = pts[vid as usize];
                m += 1;
            }
        }
        let o = orient3d(q[0], q[1], q[2], q[3]);
        if o != 0.0 {
            let cof_sign = if drop_k.is_multiple_of(2) { -1.0 } else { 1.0 };
            let perturbed = perm_sign * cof_sign * o;
            return perturbed < 0.0;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    fn next_u64(state: &mut u64) -> u64 {
        let mut z = *state;
        z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
        *state = z;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn rand_unit(state: &mut u64) -> f64 {
        let r = (next_u64(state) >> 11) as f64 / ((1u64 << 53) as f64);
        2.0 * r - 1.0
    }

    #[test]
    fn error_free_transformations_hold_exactly() {
        let mut rng = 0x1234_5678_9ABC_DEF0u64;
        for _ in 0..500 {
            let a = rand_unit(&mut rng) * 1e6;
            let b = rand_unit(&mut rng) * 1e-6;
            let (s, e) = two_sum(a, b);
            assert_eq!(s, a + b);
            // Recover using expansion sum: s + e equals a + b without cancellation
            let (s2, e2) = two_diff(s, a);
            assert_eq!(estimate(&expansion_sum(&[e2, s2], &[-b])) + e, 0.0_f64);

            let (d, de) = two_diff(a, b);
            assert_eq!(d, a - b);
            let (da, dae) = two_sum(a, -b);
            assert_eq!((d, de), (da, dae));

            let (p, _pe) = two_prod(1.0 + 1e-12, 1.0 - 1e-12);
            assert_eq!(p, (1.0 + 1e-12) * (1.0 - 1e-12));
            // Exact identity: (1 + 2^-26)(1 - 2^-26) = 1 - 2^-52, while (1 + 2^-27)(1 - 2^-27) = 1 - 2^-54
            let u = 1.0 + 2.0_f64.powi(-27);
            let v = 1.0 - 2.0_f64.powi(-27);
            let (px, py) = two_prod(u, v);
            assert_eq!(px, 1.0);
            assert_eq!(py, -2.0_f64.powi(-54));
        }
        // Extreme cross-exponent two_prod: product is normal even though operands span 600 decades
        let (px, py) = two_prod(1e300, 1e-295);
        assert!(px.is_finite() && (px - 1e5).abs() < 1e-10);
        assert!(py.is_finite());
    }

    #[test]
    fn expansions_preserve_high_dynamic_range_sums() {
        let e = grow_expansion(&[1e-20, 1.0], 1e20);
        let s = grow_expansion(&e, -1e20);
        let t = grow_expansion(&s, -1.0);
        assert!((estimate(&t) - 1e-20).abs() < 1e-35);

        let scaled = scale_expansion(&[1e-16, 1.0, 1e16], 3.0);
        let back = expansion_sum(&scaled, &[-3e16]);
        assert!((estimate(&back) - 3.0).abs() < 1e-14);
        let back2 = expansion_sum(&back, &[-3.0]);
        assert!((estimate(&back2) - 3e-16).abs() < 1e-30);
    }

    #[test]
    fn orient2d_collinear_and_tiny_perturbations() {
        // Exact collinearity with huge dynamic range (naive cross product rounds to nonzero or wrong sign)
        let a = [0.0, 0.0];
        let b = [1e12 + 1.0, 1e12 + 1.0];
        let c = [2e12 + 2.0, 2e12 + 2.0];
        assert_eq!(orient2d(a, b, c), 0.0);

        // Exact 0 on rational slope (3, 7) scaled by powers of 2
        let p0 = [1.0, 2.0];
        let p1 = [4.0, 9.0];
        let p2 = [7.0, 16.0];
        assert_eq!(orient2d(p0, p1, p2), 0.0);

        // 1e-16 perturbation that breaks naive f64 determinant
        let pa = [0.5, 0.5];
        let pb = [0.5 + 1e-8, 0.5 + 1e-8];
        let pc_pos = [0.5 + 2e-8, 0.5 + 2e-8 + 1e-16];
        let pc_neg = [0.5 + 2e-8, 0.5 + 2e-8 - 1e-16];
        assert_ne!(pc_pos[1], 0.5 + 2e-8);
        assert_ne!(pc_neg[1], 0.5 + 2e-8);
        assert!(orient2d(pa, pb, pc_pos) > 0.0);
        assert!(orient2d(pa, pb, pc_neg) < 0.0);

        // High-offset 2e-7 perturbation where naive cross-product loses precision
        let base = 1e8;
        let ha = [base, base];
        let hb = [base + 1.0, base + 1.0];
        let hc_pos = [base + 2.0, base + 2.0 + 1e-7];
        let hc_neg = [base + 2.0, base + 2.0 - 1e-7];
        assert!(orient2d(ha, hb, hc_pos) > 0.0);
        assert!(orient2d(ha, hb, hc_neg) < 0.0);

        // Shewchuk's classic exact failure grid near (0.5, 0.5): ulp(1.0) == f64::EPSILON
        let x = 0.5;
        let y = 0.5;
        let eps = f64::EPSILON;
        assert_eq!(orient2d([0.0, 0.0], [x, y], [2.0 * x, 2.0 * y]), 0.0);
        assert_ne!(2.0 * y + eps, 2.0 * y);
        assert_ne!(2.0 * y - eps, 2.0 * y);
        assert!(orient2d([0.0, 0.0], [x, y], [2.0 * x, 2.0 * y + eps]) > 0.0);
        assert!(orient2d([0.0, 0.0], [x, y], [2.0 * x, 2.0 * y - eps]) < 0.0);
    }

    #[test]
    fn orient2d_random_collinear_and_antisymmetry() {
        let mut rng = 0xCAFE_BABE_DEAD_BEEFu64;
        for _ in 0..200 {
            // Exact integer-valued coordinates on diagonal lines y = k*x + b
            let k = ((next_u64(&mut rng) % 7) as i64 - 3) as f64;
            let x0 = ((next_u64(&mut rng) % 1000) as i64 - 500) as f64;
            let x1 = x0 + ((next_u64(&mut rng) % 500) as i64 + 1) as f64;
            let x2 = x1 + ((next_u64(&mut rng) % 500) as i64 + 1) as f64;
            let a = [x0, k * x0 + 3.0];
            let b = [x1, k * x1 + 3.0];
            let c = [x2, k * x2 + 3.0];
            assert_eq!(orient2d(a, b, c), 0.0);

            let pert = (next_u64(&mut rng) & 1) as f64 * 2.0 - 1.0;
            let delta = c[1].abs().max(1.0) * 1e-14;
            let cp = [c[0], c[1] + pert * delta];
            assert_ne!(cp[1], c[1]);
            let v = orient2d(a, b, cp);
            assert!(v * pert > 0.0);
            // Antisymmetry under any transposition
            assert_eq!(orient2d(b, a, cp).signum(), -v.signum());
            assert_eq!(orient2d(a, cp, b).signum(), -v.signum());
            assert_eq!(orient2d(cp, b, a).signum(), -v.signum());
            assert_eq!(orient2d(b, cp, a).signum(), v.signum());
        }
    }

    #[test]
    fn orient3d_sign_coplanar_and_near_coplanar() {
        // (a, b, c) CCW in z=0 seen from +z: d below (z < 0) => > 0; d above (z > 0) => < 0
        let a = [0.0, 0.0, 0.0];
        let b = [1.0, 0.0, 0.0];
        let c = [0.0, 1.0, 0.0];
        assert!(orient3d(a, b, c, [0.0, 0.0, -1.0]) > 0.0);
        assert!(orient3d(a, b, c, [0.0, 0.0, 1.0]) < 0.0);
        assert_eq!(orient3d(a, b, c, [0.25, 0.25, 0.0]), 0.0);

        // Near-coplanar tetrahedron with 1e-16 perturbation at large offset
        let off = 1e6;
        let p0 = [off, off, 0.0];
        let p1 = [off + 1.0, off, 0.0];
        let p2 = [off, off + 1.0, 0.0];
        let p3_below = [off + 0.3, off + 0.3, -1e-15];
        let p3_above = [off + 0.3, off + 0.3, 1e-15];
        let p3_on = [off + 0.5, off + 0.5, 0.0];
        assert!(orient3d(p0, p1, p2, p3_below) > 0.0);
        assert!(orient3d(p0, p1, p2, p3_above) < 0.0);
        assert_eq!(orient3d(p0, p1, p2, p3_on), 0.0);

        // Antisymmetry across all swaps
        let v = orient3d(p0, p1, p2, p3_below);
        assert_eq!(orient3d(p1, p0, p2, p3_below).signum(), -v.signum());
        assert_eq!(orient3d(p0, p2, p1, p3_below).signum(), -v.signum());
        assert_eq!(orient3d(p0, p1, p3_below, p2).signum(), -v.signum());
        assert_eq!(orient3d(p1, p2, p0, p3_below).signum(), v.signum());
    }

    #[test]
    fn incircle_exact_inside_outside_cocircular_and_perturbed() {
        let a = [1.0, 0.0];
        let b = [0.0, 1.0];
        let c = [-1.0, 0.0];
        assert!(incircle(a, b, c, [0.0, 0.0]) > 0.0);
        assert!(incircle(a, b, c, [2.0, 0.0]) < 0.0);
        assert_eq!(incircle(a, b, c, [0.0, -1.0]), 0.0);

        // Pythagorean triples on circle of radius 5 centered at (1e5, 1e5)
        let cx = 1e5;
        let cy = 1e5;
        let q0 = [cx + 5.0, cy];
        let q1 = [cx + 3.0, cy + 4.0];
        let q2 = [cx - 4.0, cy + 3.0];
        let q3_on = [cx - 3.0, cy - 4.0];
        let q3_in = [cx - 3.0 + 1e-10, cy - 4.0 + 1e-10];
        let q3_out = [cx - 3.0 - 1e-10, cy - 4.0 - 1e-10];
        assert_ne!(q3_in, q3_on);
        assert_ne!(q3_out, q3_on);
        assert_eq!(incircle(q0, q1, q2, q3_on), 0.0);
        assert!(incircle(q0, q1, q2, q3_in) > 0.0);
        assert!(incircle(q0, q1, q2, q3_out) < 0.0);

        // Antisymmetry
        let v = incircle(q0, q1, q2, q3_in);
        assert_eq!(incircle(q1, q0, q2, q3_in).signum(), -v.signum());
        assert_eq!(incircle(q0, q1, q3_in, q2).signum(), -v.signum());
    }

    #[test]
    fn stage_d_exact_fallbacks_resolve_second_order_cancellation() {
        let t = 2.0_f64.powi(-60);
        let tiny = 2.0_f64.powi(-110);

        // orient2d Stage D: zero Stage B, inconclusive Stage C
        assert_eq!(orient2d([1.0, 1.0], [2.0, 2.0], [t, t]), 0.0);
        assert!(orient2d([1.0, 1.0], [2.0, 2.0], [t, t + tiny]) > 0.0);
        assert!(orient2d([1.0, 1.0], [2.0, 2.0], [t, t - tiny]) < 0.0);

        // orient3d Stage D: nonzero tails with exact/near-coplanar z ((p0, p1, p2) CCW in z=0)
        let p0 = [1.0, 0.0, 0.0];
        let p1 = [1.0, 1.0, 0.0];
        let p2 = [0.0, 1.0, 0.0];
        assert_eq!(orient3d(p0, p1, p2, [t, t, 0.0]), 0.0);
        assert!(orient3d(p0, p1, p2, [t, t, -tiny]) > 0.0);
        assert!(orient3d(p0, p1, p2, [t, t, tiny]) < 0.0);

        // incircle Stage D: circle x^2 + y^2 - 2x - 2y = 0 through (2,0), (2,2), (0,2), (0,0)
        // At d = (t, -t): x^2 + y^2 - 2x - 2y = 2*t^2 = 2^-119 > 0 => strictly outside (< 0)
        // At d = (t, -t + 2^-110): 2*t^2 - 2^-109 < 0 => strictly inside (> 0)
        let a = [2.0, 0.0];
        let b = [2.0, 2.0];
        let c = [0.0, 2.0];
        assert_eq!(incircle(a, b, c, [0.0, 0.0]), 0.0);
        assert!(incircle(a, b, c, [t, -t]) < 0.0);
        let y_in = -t + 2.0_f64.powi(-110);
        assert_ne!(y_in, -t);
        assert!(incircle(a, b, c, [t, y_in]) > 0.0);
    }

    #[test]
    fn extreme_exponent_scaling_preserves_exact_signs() {
        for &s in &[1e-150_f64, 1e150_f64] {
            // orient2d
            let a2 = [0.0, 0.0];
            let b2 = [s, 0.0];
            let c2_ccw = [0.0, s];
            let c2_col = [2.0 * s, 0.0];
            let c2_tiny = [0.5 * s, 1e-15 * s];
            assert!(orient2d(a2, b2, c2_ccw) > 0.0, "scale {s}");
            assert_eq!(orient2d(a2, b2, c2_col), 0.0, "scale {s}");
            assert!(orient2d(a2, b2, c2_tiny) > 0.0, "scale {s} tiny");
            assert!(orient2d(a2, b2, [0.5 * s, -1e-15 * s]) < 0.0, "scale {s} tiny neg");

            // orient3d
            let a3 = [0.0, 0.0, 0.0];
            let b3 = [s, 0.0, 0.0];
            let c3 = [0.0, s, 0.0];
            assert!(orient3d(a3, b3, c3, [0.0, 0.0, -s]) > 0.0, "o3d scale {s}");
            assert!(orient3d(a3, b3, c3, [0.0, 0.0, s]) < 0.0, "o3d scale {s}");
            assert_eq!(orient3d(a3, b3, c3, [0.25 * s, 0.25 * s, 0.0]), 0.0, "o3d coplanar {s}");
            assert!(orient3d(a3, b3, c3, [0.25 * s, 0.25 * s, -1e-15 * s]) > 0.0, "o3d near {s}");

            // incircle
            let i0 = [s, 0.0];
            let i1 = [0.0, s];
            let i2 = [-s, 0.0];
            assert!(incircle(i0, i1, i2, [0.0, 0.0]) > 0.0, "icc in {s}");
            assert!(incircle(i0, i1, i2, [2.0 * s, 0.0]) < 0.0, "icc out {s}");
            assert_eq!(incircle(i0, i1, i2, [0.0, -s]), 0.0, "icc on {s}");
            assert!(incircle(i0, i1, i2, [0.0, -s + 1e-14 * s]) > 0.0, "icc near in {s}");

            // insphere & orient3d_exact
            let p0 = [s, 0.0, 0.0];
            let p1 = [0.0, s, 0.0];
            let p2 = [-s, 0.0, 0.0];
            let p3 = [0.0, 0.0, s];
            assert!(tet_orient(p0, p1, p2, p3) > 0.0, "tet_orient scale {s}");
            assert!(orient3d_exact(p1, p2, p3, p0) > 0.0, "o3d_exact scale {s}");
            assert_eq!(insphere(p0, p1, p2, p3, [0.0, -s, 0.0]), 0.0, "isp on {s}");
            assert!(insphere(p0, p1, p2, p3, [0.0, 0.0, 0.0]) < 0.0, "isp in {s}");
            assert!(insphere(p0, p1, p2, p3, [0.0, -2.0 * s, 0.0]) > 0.0, "isp out {s}");
            assert!(insphere_exact(p0, p1, p2, p3, [0.0, -s + 1e-14 * s, 0.0]) < 0.0, "isp_exact near in {s}");
            assert!(insphere_exact(p0, p1, p2, p3, [0.0, -s - 1e-14 * s, 0.0]) > 0.0, "isp_exact near out {s}");
        }
    }

    #[test]
    fn insphere_exact_stage_d_and_sos_consistency() {
        // Near-cospherical at large offset with 1e-15 radial perturbation
        let s = 1.0e7_f64;
        let a = [s, s, 0.0];
        let b = [s + 1.0, s, 0.0];
        let c = [s, s + 1.0, 0.0];
        assert!(tet_orient(a, b, c, [s + 0.5, s + 0.5, 1e-15]) > 0.0);
        assert_eq!(orient3d_exact(a, b, c, [s + 0.5, s + 0.5, 0.0]), 0.0);

        let p0 = [1.0, 0.0, 0.0];
        let p1 = [0.0, 1.0, 0.0];
        let p2 = [-1.0, 0.0, 0.0];
        let p3 = [0.0, 0.0, 1.0];
        assert!(tet_orient(p0, p1, p2, p3) > 0.0);
        assert_eq!(insphere(p0, p1, p2, p3, [0.0, -1.0, 0.0]), 0.0);
        assert!(insphere(p0, p1, p2, p3, [0.0, -1.0 + 1e-14, 0.0]) < 0.0);
        assert!(insphere(p0, p1, p2, p3, [0.0, -1.0 - 1e-14, 0.0]) > 0.0);

        // Stage D cancellation on sphere x^2 + y^2 + z^2 - 2x - 2y - 2z = 0
        // Passes through (2,0,0), (0,2,0), (0,0,2), (2,2,0), (0,0,0)
        // Note tet_orient([2,0,0], [0,2,0], [2,2,0], [0,0,2]):
        // det([[-2,2,0],[0,2,0],[-2,0,2]]) = 2*(-2*2) = -8 < 0, so swap first two -> positive tet!
        let sa = [0.0, 2.0, 0.0];
        let sb = [2.0, 0.0, 0.0];
        let sc = [2.0, 2.0, 0.0];
        let sd = [0.0, 0.0, 2.0];
        assert!(tet_orient(sa, sb, sc, sd) > 0.0);
        assert_eq!(insphere(sa, sb, sc, sd, [0.0, 0.0, 0.0]), 0.0);
        let t = 2.0_f64.powi(-60);
        // At e = (t, -t, 0): x^2+y^2+z^2 - 2x - 2y - 2z = 2*t^2 > 0 => outside (> 0)
        assert!(insphere(sa, sb, sc, sd, [t, -t, 0.0]) > 0.0);
        // At e = (t, -t + 2^-110, 0): < 0 => inside (< 0)
        assert!(insphere(sa, sb, sc, sd, [t, -t + 2.0_f64.powi(-110), 0.0]) < 0.0);

        // SoS tie-breaking invariance under even vertex permutations
        let pts = [p0, p1, p2, p3, [0.0, -1.0, 0.0]];
        let s1 = in_circumsphere_sos(&pts, [0, 1, 2, 3], 4);
        let s2 = in_circumsphere_sos(&pts, [1, 2, 0, 3], 4);
        let s3 = in_circumsphere_sos(&pts, [2, 3, 0, 1], 4);
        assert_eq!(s1, s2);
        assert_eq!(s1, s3);
    }
}
