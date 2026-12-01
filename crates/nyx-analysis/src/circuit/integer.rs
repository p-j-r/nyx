// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Exact checked `i128` Smith/Hermite Normal Form and unimodular integer lattice utilities.

use nyx_physics::Error;

/// Exact Smith Normal Form decomposition `S = U * A * V` over `i128`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SnfResult {
    /// Diagonal invariant factors `d_0 | d_1 | ... | d_{rank-1}` (`>= 0`).
    pub diag: Vec<i128>,
    pub rank: usize,
    pub u: Vec<Vec<i128>>,
    pub u_inv: Vec<Vec<i128>>,
    pub v: Vec<Vec<i128>>,
    pub v_inv: Vec<Vec<i128>>,
}

/// Exact row-wise Hermite Normal Form decomposition `H = U * A` (`U in GL(m, Z)`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HnfResult {
    pub h: Vec<Vec<i128>>,
    pub u: Vec<Vec<i128>>,
    pub u_inv: Vec<Vec<i128>>,
    pub pivot_cols: Vec<usize>,
}

fn eye_i128(n: usize) -> Vec<Vec<i128>> {
    let mut m = vec![vec![0i128; n]; n];
    for (i, row) in m.iter_mut().enumerate() {
        row[i] = 1;
    }
    m
}

fn add_scaled(a: i128, q: i128, b: i128) -> Result<i128, Error> {
    let prod = q.checked_mul(b).ok_or_else(|| Error::invalid("i128 overflow during unimodular multiply"))?;
    a.checked_add(prod).ok_or_else(|| Error::invalid("i128 overflow during unimodular addition"))
}

fn row_swap(m: &mut [Vec<i128>], i: usize, j: usize) {
    if i != j {
        m.swap(i, j);
    }
}

fn col_swap(m: &mut [Vec<i128>], i: usize, j: usize) {
    if i != j {
        for row in m.iter_mut() {
            row.swap(i, j);
        }
    }
}

fn row_neg(m: &mut [Vec<i128>], i: usize) -> Result<(), Error> {
    for x in &mut m[i] {
        *x = x.checked_neg().ok_or_else(|| Error::invalid("i128 overflow negating row"))?;
    }
    Ok(())
}

fn col_neg(m: &mut [Vec<i128>], j: usize) -> Result<(), Error> {
    for row in m.iter_mut() {
        row[j] = row[j].checked_neg().ok_or_else(|| Error::invalid("i128 overflow negating column"))?;
    }
    Ok(())
}

fn row_add_scaled(m: &mut [Vec<i128>], dst: usize, src: usize, q: i128) -> Result<(), Error> {
    if q == 0 || dst == src {
        return Ok(());
    }
    let cols = m[dst].len();
    #[allow(clippy::needless_range_loop)]
    for c in 0..cols {
        let s_val = m[src][c];
        m[dst][c] = add_scaled(m[dst][c], q, s_val)?;
    }
    Ok(())
}

fn col_add_scaled(m: &mut [Vec<i128>], dst: usize, src: usize, q: i128) -> Result<(), Error> {
    if q == 0 || dst == src {
        return Ok(());
    }
    for row in m.iter_mut() {
        let s_val = row[src];
        row[dst] = add_scaled(row[dst], q, s_val)?;
    }
    Ok(())
}

/// Computes exact row-wise Hermite Normal Form `H = U * A` with `U in GL(m, Z)` and tracked `U^{-1}`.
pub fn hnf_i128(a: &[Vec<i128>]) -> Result<HnfResult, Error> {
    let m = a.len();
    let n = a.first().map_or(0, Vec::len);
    if a.iter().any(|r| r.len() != n) {
        return Err(Error::invalid("hnf_i128 matrix has ragged rows"));
    }
    let mut h = a.to_vec();
    let mut u = eye_i128(m);
    let mut u_inv = eye_i128(m);
    let mut pivot_cols = Vec::new();
    let mut r = 0usize;

    for col in 0..n {
        if r >= m {
            break;
        }
        loop {
            let best = (r..m).filter(|&i| h[i][col] != 0).min_by_key(|&i| h[i][col].unsigned_abs());
            let Some(p_idx) = best else {
                break;
            };
            row_swap(&mut h, r, p_idx);
            row_swap(&mut u, r, p_idx);
            col_swap(&mut u_inv, r, p_idx);
            if h[r][col] < 0 {
                row_neg(&mut h, r)?;
                row_neg(&mut u, r)?;
                col_neg(&mut u_inv, r)?;
            }
            let piv = h[r][col];
            let mut reduced_any = false;
            for i in (r + 1)..m {
                if h[i][col] != 0 {
                    let q = h[i][col].div_euclid(piv);
                    row_add_scaled(&mut h, i, r, -q)?;
                    row_add_scaled(&mut u, i, r, -q)?;
                    col_add_scaled(&mut u_inv, r, i, q)?;
                    if h[i][col] != 0 {
                        reduced_any = true;
                    }
                }
            }
            if !reduced_any {
                break;
            }
        }
        if h[r][col] != 0 {
            let piv = h[r][col];
            for i in 0..r {
                let q = h[i][col].div_euclid(piv);
                if q != 0 {
                    row_add_scaled(&mut h, i, r, -q)?;
                    row_add_scaled(&mut u, i, r, -q)?;
                    col_add_scaled(&mut u_inv, r, i, q)?;
                }
            }
            pivot_cols.push(col);
            r += 1;
        }
    }

    Ok(HnfResult { h, u, u_inv, pivot_cols })
}

/// Computes exact Smith Normal Form `S = U * A * V` with `U in GL(m, Z)`, `V in GL(n, Z)`, and exact tracked inverses.
pub fn snf_i128(a: &[Vec<i128>]) -> Result<SnfResult, Error> {
    let m = a.len();
    let n = a.first().map_or(0, Vec::len);
    if a.iter().any(|r| r.len() != n) {
        return Err(Error::invalid("snf_i128 matrix has ragged rows"));
    }
    let mut s = a.to_vec();
    let mut u = eye_i128(m);
    let mut u_inv = eye_i128(m);
    let mut v = eye_i128(n);
    let mut v_inv = eye_i128(n);

    let k = m.min(n);
    let mut rank = 0usize;
    let mut diag = Vec::with_capacity(k);

    for t in 0..k {
        loop {
            let mut best: Option<(usize, usize, u128)> = None;
            for (i, row) in s.iter().enumerate().skip(t) {
                for (j, &val) in row.iter().enumerate().skip(t) {
                    if val != 0 {
                        let av = val.unsigned_abs();
                        if best.is_none_or(|(_, _, b)| av < b) {
                            best = Some((i, j, av));
                        }
                    }
                }
            }
            let Some((bi, bj, _)) = best else {
                break;
            };
            if bi != t {
                row_swap(&mut s, t, bi);
                row_swap(&mut u, t, bi);
                col_swap(&mut u_inv, t, bi);
            }
            if bj != t {
                col_swap(&mut s, t, bj);
                col_swap(&mut v, t, bj);
                row_swap(&mut v_inv, t, bj);
            }
            if s[t][t] < 0 {
                row_neg(&mut s, t)?;
                row_neg(&mut u, t)?;
                col_neg(&mut u_inv, t)?;
            }
            let piv = s[t][t];
            let mut again = false;
            for i in (t + 1)..m {
                if s[i][t] != 0 {
                    let q = s[i][t].div_euclid(piv);
                    row_add_scaled(&mut s, i, t, -q)?;
                    row_add_scaled(&mut u, i, t, -q)?;
                    col_add_scaled(&mut u_inv, t, i, q)?;
                    if s[i][t] != 0 {
                        again = true;
                    }
                }
            }
            for j in (t + 1)..n {
                if s[t][j] != 0 {
                    let q = s[t][j].div_euclid(piv);
                    col_add_scaled(&mut s, j, t, -q)?;
                    col_add_scaled(&mut v, j, t, -q)?;
                    row_add_scaled(&mut v_inv, t, j, q)?;
                    if s[t][j] != 0 {
                        again = true;
                    }
                }
            }
            if again {
                continue;
            }
            let mut indivisible: Option<usize> = None;
            'outer: for (i, row) in s.iter().enumerate().skip(t + 1) {
                for &val in row.iter().skip(t + 1) {
                    if val % piv != 0 {
                        indivisible = Some(i);
                        break 'outer;
                    }
                }
            }
            if let Some(i_bad) = indivisible {
                row_add_scaled(&mut s, t, i_bad, 1)?;
                row_add_scaled(&mut u, t, i_bad, 1)?;
                col_add_scaled(&mut u_inv, i_bad, t, -1)?;
                continue;
            }
            break;
        }
        let d = s.get(t).and_then(|r| r.get(t)).copied().unwrap_or(0);
        if d == 0 {
            break;
        }
        diag.push(d);
        rank += 1;
    }

    Ok(SnfResult { diag, rank, u, u_inv, v, v_inv })
}

/// Exact fraction-free Bareiss determinant of a square `i128` matrix.
pub fn det_i128(mat: &[Vec<i128>]) -> Result<i128, Error> {
    let n = mat.len();
    if n == 0 {
        return Ok(1);
    }
    if mat.iter().any(|r| r.len() != n) {
        return Err(Error::invalid("det_i128 matrix must be square"));
    }
    let mut a = mat.to_vec();
    let mut sign = 1i128;
    let mut prev_piv = 1i128;
    for k in 0..(n - 1) {
        if a[k][k] == 0 {
            let swap_r = ((k + 1)..n).find(|&i| a[i][k] != 0);
            let Some(sr) = swap_r else {
                return Ok(0);
            };
            a.swap(k, sr);
            sign = -sign;
        }
        let piv = a[k][k];
        for i in (k + 1)..n {
            for j in (k + 1)..n {
                let p1 = a[i][j].checked_mul(piv).ok_or_else(|| Error::invalid("i128 overflow in determinant"))?;
                let p2 = a[i][k].checked_mul(a[k][j]).ok_or_else(|| Error::invalid("i128 overflow in determinant"))?;
                let diff = p1.checked_sub(p2).ok_or_else(|| Error::invalid("i128 overflow in determinant"))?;
                a[i][j] = diff / prev_piv;
            }
        }
        prev_piv = piv;
    }
    a[n - 1][n - 1].checked_mul(sign).ok_or_else(|| Error::invalid("i128 overflow in determinant"))
}

/// Exact inverse of an integer unimodular matrix (`|det U| == 1`).
pub fn inv_unimodular_i128(u: &[Vec<i128>]) -> Result<Vec<Vec<i128>>, Error> {
    let n = u.len();
    if u.iter().any(|r| r.len() != n) {
        return Err(Error::invalid("inv_unimodular_i128 matrix must be square"));
    }
    let det = det_i128(u)?;
    if det.unsigned_abs() != 1 {
        return Err(Error::invalid(format!("matrix is not unimodular (|det| = {}, expected 1)", det.unsigned_abs())));
    }
    let snf = snf_i128(u)?;
    if snf.rank != n || snf.diag.iter().any(|&d| d != 1) {
        return Err(Error::invalid("unimodular SNF diagonal is not all 1"));
    }
    // U * (V * U_snf) = I -> check U * V * U_snf == U * inv? Wait: S = U_l * U * V_r = I => U^{-1} = V_r * U_l!
    let mut inv = vec![vec![0i128; n]; n];
    for (i, inv_row) in inv.iter_mut().enumerate() {
        for (j, cell) in inv_row.iter_mut().enumerate() {
            let mut acc = 0i128;
            for k in 0..n {
                acc = add_scaled(acc, snf.v[i][k], snf.u[k][j])?;
            }
            *cell = acc;
        }
    }
    Ok(inv)
}

/// Exact fraction-free de Weger integral LLL column reduction `B_red = B * U` (`|det U| == 1`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LllResult {
    pub reduced: Vec<Vec<i128>>,
    pub u: Vec<Vec<i128>>,
    pub u_inv: Vec<Vec<i128>>,
    pub swaps: usize,
}

fn dot_cols_checked(b: &[Vec<i128>], col_a: usize, col_b: usize) -> Result<i128, Error> {
    let mut acc = 0i128;
    for row in b {
        acc = add_scaled(acc, row[col_a], row[col_b])?;
    }
    Ok(acc)
}

fn compute_gram_de_weger(b: &[Vec<i128>], n: usize) -> Result<(Vec<i128>, Vec<Vec<i128>>), Error> {
    let mut d = vec![0i128; n + 1];
    d[0] = 1;
    let mut lam = vec![vec![0i128; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut u = dot_cols_checked(b, i, j)?;
            for l in 0..j {
                let du = d[l + 1].checked_mul(u).ok_or_else(|| Error::invalid("i128 overflow in LLL Gram step"))?;
                let prod =
                    lam[i][l].checked_mul(lam[j][l]).ok_or_else(|| Error::invalid("i128 overflow in LLL lambda"))?;
                let diff = du.checked_sub(prod).ok_or_else(|| Error::invalid("i128 overflow in LLL Gram update"))?;
                u = diff / d[l];
            }
            if j < i {
                lam[i][j] = u;
            } else {
                if u <= 0 {
                    return Err(Error::invalid("lll_reduce_columns_i128 requires linearly independent columns"));
                }
                d[i + 1] = u;
            }
        }
    }
    Ok((d, lam))
}

fn size_reduce_de_weger(
    b: &mut [Vec<i128>],
    u: &mut [Vec<i128>],
    u_inv: &mut [Vec<i128>],
    d: &[i128],
    lam: &mut [Vec<i128>],
    k: usize,
    j: usize,
) -> Result<(), Error> {
    let dk = d[j + 1];
    let lkj = lam[k][j];
    let two_abs_l = lkj.unsigned_abs().checked_mul(2);
    let dk_u = dk.unsigned_abs();
    if two_abs_l.is_none_or(|v| v > dk_u) {
        let two_l = lkj.checked_mul(2).ok_or_else(|| Error::invalid("i128 overflow in LLL size_reduce"))?;
        let signed_dk = if lkj >= 0 { dk } else { -dk };
        let num = two_l.checked_add(signed_dk).ok_or_else(|| Error::invalid("i128 overflow in LLL rounding"))?;
        let two_dk = dk.checked_mul(2).ok_or_else(|| Error::invalid("i128 overflow in LLL denominator"))?;
        let q = num / two_dk;
        if q != 0 {
            col_add_scaled(b, k, j, -q)?;
            col_add_scaled(u, k, j, -q)?;
            row_add_scaled(u_inv, j, k, q)?;
            let q_dk = q.checked_mul(dk).ok_or_else(|| Error::invalid("i128 overflow updating LLL lambda"))?;
            lam[k][j] = lam[k][j].checked_sub(q_dk).ok_or_else(|| Error::invalid("i128 overflow in LLL lambda"))?;
            let (head, tail) = lam.split_at_mut(k);
            for (dst, &ljl) in tail[0].iter_mut().zip(&head[j][..j]) {
                let q_ljl = q.checked_mul(ljl).ok_or_else(|| Error::invalid("i128 overflow in LLL lambda row"))?;
                *dst = dst.checked_sub(q_ljl).ok_or_else(|| Error::invalid("i128 overflow in LLL lambda row"))?;
            }
        }
    }
    Ok(())
}

#[inline]
fn mul_u128_wide(a: u128, b: u128) -> (u128, u128) {
    let mask64 = u128::from(u64::MAX);
    let (a0, a1) = (a & mask64, a >> 64);
    let (b0, b1) = (b & mask64, b >> 64);
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 64) + (p01 & mask64) + (p10 & mask64);
    let lo = (p00 & mask64) | ((mid & mask64) << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
    (hi, lo)
}

#[inline]
fn add_u256(a: (u128, u128), b: (u128, u128)) -> (u128, u128) {
    let (lo, carry) = a.1.overflowing_add(b.1);
    (a.0 + b.0 + u128::from(carry), lo)
}

#[inline]
fn mul_u256_small(a: (u128, u128), s: u128) -> (u128, u128) {
    let (_, a_lo) = a;
    let (c_hi, lo) = mul_u128_wide(a_lo, s);
    let (_, hi_part) = mul_u128_wide(a.0, s);
    (hi_part + c_hi, lo)
}

fn lovasz_violated(d_prev: i128, d_curr: i128, d_next: i128, lam_k_km1: i128) -> bool {
    // 4 * (d[k-1] * d[k+1] + lam[k][k-1]^2) < 3 * d[k]^2 (exact u256 arithmetic)
    let prod = mul_u128_wide(d_prev as u128, d_next as u128);
    let lam_sq = mul_u128_wide(lam_k_km1.unsigned_abs(), lam_k_km1.unsigned_abs());
    let lhs = mul_u256_small(add_u256(prod, lam_sq), 4);
    let dk_sq = mul_u128_wide(d_curr as u128, d_curr as u128);
    let rhs = mul_u256_small(dk_sq, 3);
    lhs < rhs
}

/// Computes exact de Weger integral LLL reduction (`delta = 3/4`) on linearly independent columns of `basis`.
/// Returns `B_red = basis * U` with `|det U| == 1` and tracked inverse `U * U_inv == I`.
pub fn lll_reduce_columns_i128(basis: &[Vec<i128>]) -> Result<LllResult, Error> {
    const MAX_SWAPS: usize = 10_000;
    let n = basis.first().map_or(0, Vec::len);
    if basis.iter().any(|r| r.len() != n) {
        return Err(Error::invalid("lll_reduce_columns_i128 matrix has ragged rows"));
    }
    let mut b = basis.to_vec();
    let mut u = eye_i128(n);
    let mut u_inv = eye_i128(n);
    if n == 0 {
        return Ok(LllResult { reduced: b, u, u_inv, swaps: 0 });
    }

    let (mut d, mut lam) = compute_gram_de_weger(&b, n)?;
    let mut k = 1usize;
    let mut swaps = 0usize;
    while k < n {
        size_reduce_de_weger(&mut b, &mut u, &mut u_inv, &d, &mut lam, k, k - 1)?;
        if lovasz_violated(d[k - 1], d[k], d[k + 1], lam[k][k - 1]) && swaps < MAX_SWAPS {
            col_swap(&mut b, k - 1, k);
            col_swap(&mut u, k - 1, k);
            row_swap(&mut u_inv, k - 1, k);
            (d, lam) = compute_gram_de_weger(&b, n)?;
            swaps += 1;
            k = (k - 1).max(1);
        } else {
            for j in (0..(k - 1)).rev() {
                size_reduce_de_weger(&mut b, &mut u, &mut u_inv, &d, &mut lam, k, j)?;
            }
            k += 1;
        }
    }

    // Canonical sign normalization: first nonzero entry of each column is positive.
    for j in 0..n {
        if let Some(first_nz) = b.iter().map(|row| row[j]).find(|&v| v != 0) {
            if first_nz < 0 {
                col_neg(&mut b, j)?;
                col_neg(&mut u, j)?;
                row_neg(&mut u_inv, j)?;
            }
        }
    }

    Ok(LllResult { reduced: b, u, u_inv, swaps })
}

/// Enforces that the periodic coordinate block of a custom integer transformation satisfies `|det Z_pp| == 1`.
pub fn validate_unimodular_z_pp(z_pp: &[Vec<i64>]) -> Result<(), Error> {
    let mat: Vec<Vec<i128>> = z_pp.iter().map(|row| row.iter().map(|&x| i128::from(x)).collect()).collect();
    let d = det_i128(&mat)?;
    if d.unsigned_abs() != 1 {
        return Err(Error::invalid(format!(
            "custom_z periodic submatrix Z_pp must be unimodular (|det(Z_pp)| == 1, got {})",
            d.unsigned_abs()
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matmul_i128(a: &[Vec<i128>], b: &[Vec<i128>]) -> Vec<Vec<i128>> {
        let m = a.len();
        let k = b.len();
        let n = b.first().map_or(0, Vec::len);
        let mut out = vec![vec![0i128; n]; m];
        for i in 0..m {
            for j in 0..n {
                for p in 0..k {
                    out[i][j] += a[i][p] * b[p][j];
                }
            }
        }
        out
    }

    #[test]
    fn snf_and_unimodular_inverse_satisfy_exact_identities() {
        let a = vec![vec![2, 4, 4], vec![-6, 6, 12], vec![10, -4, -16]];
        let res = snf_i128(&a).unwrap();
        assert_eq!(det_i128(&res.u).unwrap().abs(), 1);
        assert_eq!(det_i128(&res.v).unwrap().abs(), 1);
        assert_eq!(matmul_i128(&res.u, &res.u_inv), eye_i128(3));
        assert_eq!(matmul_i128(&res.v, &res.v_inv), eye_i128(3));

        let s_rec = matmul_i128(&matmul_i128(&res.u, &a), &res.v);
        for (idx, row) in s_rec.iter().enumerate() {
            for (jdx, &val) in row.iter().enumerate() {
                let want = if idx == jdx && idx < res.diag.len() { res.diag[idx] } else { 0 };
                assert_eq!(val, want, "S[{idx},{jdx}]");
            }
        }

        let u_uni = vec![vec![1, 2, -1], vec![0, 1, 3], vec![0, 0, -1]];
        let inv = inv_unimodular_i128(&u_uni).unwrap();
        assert_eq!(matmul_i128(&u_uni, &inv), eye_i128(3));
        assert!(validate_unimodular_z_pp(&[vec![1, 1], vec![1, 2]]).is_ok());
        assert!(validate_unimodular_z_pp(&[vec![2, 0], vec![0, 1]]).is_err());
    }

    #[test]
    fn hnf_reduces_integer_lattice_exactly() {
        let a = vec![vec![4, 6, 8], vec![2, 4, 6], vec![6, 10, 14]];
        let h = hnf_i128(&a).unwrap();
        assert_eq!(det_i128(&h.u).unwrap().abs(), 1);
        assert_eq!(matmul_i128(&h.u, &h.u_inv), eye_i128(3));
        assert_eq!(matmul_i128(&h.u, &a), h.h);
        assert_eq!(h.pivot_cols.len(), 2);
        assert!(h.h[2].iter().all(|&x| x == 0));
    }

    fn frob_sq(a: &[Vec<i128>]) -> i128 {
        a.iter().flatten().map(|&x| x * x).sum()
    }

    #[test]
    fn lll_reduces_skewed_and_rectangular_bases_unimodularly() {
        // 1. 2x2 skewed unimodular
        let b2 = vec![vec![1, 5], vec![0, 1]];
        let r2 = lll_reduce_columns_i128(&b2).unwrap();
        assert_eq!(det_i128(&r2.u).unwrap().abs(), 1);
        assert_eq!(matmul_i128(&r2.u, &r2.u_inv), eye_i128(2));
        assert_eq!(matmul_i128(&b2, &r2.u), r2.reduced);
        assert!(frob_sq(&r2.reduced) < frob_sq(&b2));
        assert_eq!(frob_sq(&r2.reduced), 2);

        // 2. 3x3 skewed unimodular (requires swaps + size reductions)
        let b3 = vec![vec![1, 2, 7], vec![0, 1, 3], vec![0, 0, 1]];
        let r3 = lll_reduce_columns_i128(&b3).unwrap();
        assert_eq!(det_i128(&r3.u).unwrap().abs(), 1);
        assert_eq!(matmul_i128(&r3.u, &r3.u_inv), eye_i128(3));
        assert_eq!(matmul_i128(&b3, &r3.u), r3.reduced);
        assert!(frob_sq(&r3.reduced) < frob_sq(&b3));
        assert_eq!(frob_sq(&r3.reduced), 3);

        // 3. Rectangular 4x3 full-column-rank basis
        let brect = vec![vec![1, 4, 11], vec![0, 2, 7], vec![1, 3, 9], vec![0, 1, 3]];
        let rr = lll_reduce_columns_i128(&brect).unwrap();
        assert_eq!(det_i128(&rr.u).unwrap().abs(), 1);
        assert_eq!(matmul_i128(&rr.u, &rr.u_inv), eye_i128(3));
        assert_eq!(matmul_i128(&brect, &rr.u), rr.reduced);
        assert!(frob_sq(&rr.reduced) < frob_sq(&brect));

        // 4. Already orthogonal identity basis is untouched
        let rid = lll_reduce_columns_i128(&eye_i128(3)).unwrap();
        assert_eq!(rid.u, eye_i128(3));
        assert_eq!(rid.swaps, 0);

        // 5. Rank-deficient input rejected cleanly
        let dep = vec![vec![1, 2], vec![2, 4]];
        assert!(lll_reduce_columns_i128(&dep).is_err());
    }
}
