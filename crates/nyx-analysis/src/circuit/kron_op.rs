// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Matrix-free tensor-product Hamiltonian operator (`KronSumOperator`) implementing `femcore::linalg::LinearOperator<C64>`
//! with fixed-chunk deterministic row parallelism and shifted diagonal preconditioning for `lobpcg`.

use crate::circuit::ir::HamiltonianIr;
use femcore::linalg::dense::Dense;
use femcore::linalg::linop::{LinearOperator, Preconditioner};
use femcore::linalg::scalar::{Scalar, C64};
use std::sync::Arc;

#[derive(Clone, Debug)]
struct SparseRows {
    rows: Vec<Vec<(usize, C64)>>,
}

impl SparseRows {
    fn from_dense(m: &Dense<C64>) -> Self {
        let mut rows = Vec::with_capacity(m.rows());
        for r in 0..m.rows() {
            let mut row = Vec::new();
            for c in 0..m.cols() {
                let v = m[(r, c)];
                if v.norm_sqr() > 1.0e-32 {
                    row.push((c, v));
                }
            }
            rows.push(row);
        }
        Self { rows }
    }

    fn from_adjoint(m: &Dense<C64>) -> Self {
        let mut rows = Vec::with_capacity(m.cols());
        for r in 0..m.cols() {
            let mut row = Vec::new();
            for c in 0..m.rows() {
                let v = m[(c, r)].conj();
                if v.norm_sqr() > 1.0e-32 {
                    row.push((c, v));
                }
            }
            rows.push(row);
        }
        Self { rows }
    }
}

#[derive(Clone, Debug)]
struct PreparedTwoBody {
    mode_a: usize,
    mode_b: usize,
    rows_a: SparseRows,
    rows_b: SparseRows,
    coeff: f64,
}

#[derive(Clone, Debug)]
struct PreparedCosine {
    coeff_fwd: C64,
    coeff_adj: C64,
    modes: Vec<usize>,
    fwd_factors: Vec<SparseRows>,
    adj_factors: Vec<SparseRows>,
}

/// Matrix-free tensor-product Hermitian operator `H + shift * I`.
#[derive(Clone, Debug)]
pub struct KronSumOperator {
    pub dims: Vec<usize>,
    pub strides: Vec<usize>,
    pub d_tot: usize,
    pub const_diag_hz: f64,
    pub shift_hz: f64,
    one_body: Vec<SparseRows>,
    two_body: Vec<PreparedTwoBody>,
    cosines: Vec<PreparedCosine>,
    pub diag_hz: Vec<f64>,
}

impl KronSumOperator {
    pub fn new(ir: Arc<HamiltonianIr>, shift_hz: f64) -> Self {
        let n_modes = ir.dims.len();
        let one_body: Vec<SparseRows> = ir.one_body.iter().map(SparseRows::from_dense).collect();
        let two_body: Vec<PreparedTwoBody> = ir
            .two_body
            .iter()
            .map(|tb| PreparedTwoBody {
                mode_a: tb.mode_a,
                mode_b: tb.mode_b,
                rows_a: SparseRows::from_dense(&tb.op_a),
                rows_b: SparseRows::from_dense(&tb.op_b),
                coeff: tb.coeff,
            })
            .collect();
        let cosines: Vec<PreparedCosine> = ir
            .cosine_terms
            .iter()
            .map(|ct| {
                let phase = C64::new(ct.phase_rad.cos(), ct.phase_rad.sin());
                let coeff_fwd = phase.scale(ct.coeff_hz);
                let coeff_adj = coeff_fwd.conj();
                let mut modes = Vec::with_capacity(ct.factors.len());
                let mut fwd_factors = Vec::with_capacity(ct.factors.len());
                let mut adj_factors = Vec::with_capacity(ct.factors.len());
                for (m, u) in &ct.factors {
                    modes.push(*m);
                    fwd_factors.push(SparseRows::from_dense(u));
                    adj_factors.push(SparseRows::from_adjoint(u));
                }
                PreparedCosine { coeff_fwd, coeff_adj, modes, fwd_factors, adj_factors }
            })
            .collect();

        // Exact real diagonal `diag(H)[r]` for preconditioning & Gershgorin shift estimates
        let mut diag_hz = vec![ir.const_offset_hz; ir.d_tot];
        for (r, d_val) in diag_hz.iter_mut().enumerate() {
            let mut acc = 0.0_f64;
            for m in 0..n_modes {
                let rm = (r / ir.strides[m]) % ir.dims[m];
                acc += ir.one_body[m][(rm, rm)].re;
            }
            for tb in &ir.two_body {
                let ra = (r / ir.strides[tb.mode_a]) % ir.dims[tb.mode_a];
                let rb = (r / ir.strides[tb.mode_b]) % ir.dims[tb.mode_b];
                acc += tb.coeff * (tb.op_a[(ra, ra)] * tb.op_b[(rb, rb)]).re;
            }
            for ct in &ir.cosine_terms {
                let mut prod = C64::ONE;
                for (m, u) in &ct.factors {
                    let rm = (r / ir.strides[*m]) % ir.dims[*m];
                    prod *= u[(rm, rm)];
                }
                let phase = C64::new(ct.phase_rad.cos(), ct.phase_rad.sin()).scale(ct.coeff_hz);
                let term = phase * prod;
                acc += term.re + term.conj().re;
            }
            *d_val += acc;
        }

        Self {
            dims: ir.dims.clone(),
            strides: ir.strides.clone(),
            d_tot: ir.d_tot,
            const_diag_hz: ir.const_offset_hz,
            shift_hz,
            one_body,
            two_body,
            cosines,
            diag_hz,
        }
    }

    /// Upper bound on off-diagonal spectral radius `max_row sum_{c != r} |H_{rc}|` for safe shift selection.
    pub fn off_diag_gershgorin_bound(&self) -> f64 {
        let mut bound = 0.0_f64;
        for m in 0..self.dims.len() {
            let mut max_row_off = 0.0_f64;
            for (r, cols) in self.one_body[m].rows.iter().enumerate() {
                let s: f64 = cols.iter().filter(|&&(c, _)| c != r).map(|(_, v)| v.norm()).sum();
                max_row_off = max_row_off.max(s);
            }
            bound += max_row_off;
        }
        for tb in &self.two_body {
            let na: f64 =
                tb.rows_a.rows.iter().map(|r| r.iter().map(|(_, v)| v.norm()).sum::<f64>()).fold(0.0_f64, f64::max);
            let nb: f64 =
                tb.rows_b.rows.iter().map(|r| r.iter().map(|(_, v)| v.norm()).sum::<f64>()).fold(0.0_f64, f64::max);
            bound += tb.coeff.abs() * na * nb;
        }
        for cos in &self.cosines {
            // Unitary tensor product has |coeff_fwd| * 1 row norm on each branch, times 2 for + adj
            bound += 2.0 * cos.coeff_fwd.norm();
        }
        bound
    }

    #[inline]
    fn eval_row(&self, r: usize, x: &[C64]) -> C64 {
        let n_modes = self.dims.len();
        let mut acc = x[r].scale(self.const_diag_hz + self.shift_hz);

        // 1-body terms
        for m in 0..n_modes {
            let rm = (r / self.strides[m]) % self.dims[m];
            let sm = self.strides[m];
            let base = r - rm * sm;
            for &(cm, vm) in &self.one_body[m].rows[rm] {
                acc += vm * x[base + cm * sm];
            }
        }

        // 2-body terms
        for tb in &self.two_body {
            let (ma, mb) = (tb.mode_a, tb.mode_b);
            let (sa, da) = (self.strides[ma], self.dims[ma]);
            let (sb, db) = (self.strides[mb], self.dims[mb]);
            let ra = (r / sa) % da;
            let rb = (r / sb) % db;
            let base = r - ra * sa - rb * sb;
            for &(ca, va) in &tb.rows_a.rows[ra] {
                let va_s = va.scale(tb.coeff);
                let col_a = base + ca * sa;
                for &(cb, vb) in &tb.rows_b.rows[rb] {
                    acc += va_s * vb * x[col_a + cb * sb];
                }
            }
        }

        // Conjugate cosine monomial terms
        for cos in &self.cosines {
            let k_len = cos.modes.len();
            let mut base = r;
            if k_len <= 16 {
                let mut r_idx = [0usize; 16];
                let mut s_arr = [0usize; 16];
                for (pos, &m) in cos.modes.iter().enumerate() {
                    let rm = (r / self.strides[m]) % self.dims[m];
                    let sm = self.strides[m];
                    r_idx[pos] = rm;
                    s_arr[pos] = sm;
                    base -= rm * sm;
                }
                acc += eval_factor_product(&cos.fwd_factors, &r_idx[..k_len], &s_arr[..k_len], base, cos.coeff_fwd, x);
                acc += eval_factor_product(&cos.adj_factors, &r_idx[..k_len], &s_arr[..k_len], base, cos.coeff_adj, x);
            } else {
                let mut r_idx = Vec::with_capacity(k_len);
                let mut s_arr = Vec::with_capacity(k_len);
                for &m in &cos.modes {
                    let rm = (r / self.strides[m]) % self.dims[m];
                    let sm = self.strides[m];
                    r_idx.push(rm);
                    s_arr.push(sm);
                    base -= rm * sm;
                }
                acc += eval_factor_product(&cos.fwd_factors, &r_idx, &s_arr, base, cos.coeff_fwd, x);
                acc += eval_factor_product(&cos.adj_factors, &r_idx, &s_arr, base, cos.coeff_adj, x);
            }
        }

        acc
    }

    /// Matrix-free expectation / transition inner product `x^H H y` (`shift_hz` NOT added).
    pub fn matrix_element(&self, ir: &HamiltonianIr, left: &[C64], right: &[C64]) -> C64 {
        let mut op_no_shift = Self::new(Arc::new(ir.clone()), 0.0);
        op_no_shift.shift_hz = 0.0;
        let mut tmp = vec![C64::ZERO; self.d_tot];
        op_no_shift.apply(right, &mut tmp);
        femcore::linalg::vecops::dotc(left, &tmp)
    }
}

fn eval_factor_product(
    factors: &[SparseRows],
    r_idx: &[usize],
    strides: &[usize],
    base_col: usize,
    weight: C64,
    x: &[C64],
) -> C64 {
    match factors.len() {
        0 => weight * x[base_col],
        1 => {
            let s0 = strides[0];
            let mut s = C64::ZERO;
            for &(c0, v0) in &factors[0].rows[r_idx[0]] {
                s += (weight * v0) * x[base_col + c0 * s0];
            }
            s
        }
        2 => {
            let (s0, s1) = (strides[0], strides[1]);
            let mut s = C64::ZERO;
            for &(c0, v0) in &factors[0].rows[r_idx[0]] {
                let w0 = weight * v0;
                let b0 = base_col + c0 * s0;
                for &(c1, v1) in &factors[1].rows[r_idx[1]] {
                    s += (w0 * v1) * x[b0 + c1 * s1];
                }
            }
            s
        }
        _ => {
            let s0 = strides[0];
            let mut s = C64::ZERO;
            for &(c0, v0) in &factors[0].rows[r_idx[0]] {
                s += eval_factor_product(&factors[1..], &r_idx[1..], &strides[1..], base_col + c0 * s0, weight * v0, x);
            }
            s
        }
    }
}

impl LinearOperator<C64> for KronSumOperator {
    fn dim(&self) -> usize {
        self.d_tot
    }

    fn apply(&self, x: &[C64], y: &mut [C64]) {
        const ROW_CHUNK: usize = 64;
        let parallel = self.d_tot >= 512 && femcore::par::threads() > 1;
        femcore::par::for_chunks_mut(y, ROW_CHUNK, parallel, |ci, chunk| {
            let start = ci * ROW_CHUNK;
            for (k, out) in chunk.iter_mut().enumerate() {
                *out = self.eval_row(start + k, x);
            }
        });
    }
}

/// Diagonal shifted Jacobi preconditioner `M^{-1}_i = 1 / max(diag(H)_i - diag_min + floor_gap, floor_gap)`.
#[derive(Clone, Debug)]
pub struct DiagShiftPreconditioner {
    inv_diag: Vec<f64>,
}

impl DiagShiftPreconditioner {
    pub fn from_operator(op: &KronSumOperator, floor_gap_hz: f64) -> Self {
        let d_min = op.diag_hz.iter().copied().fold(f64::INFINITY, f64::min);
        let floor = floor_gap_hz.max(1.0e5);
        let inv_diag = op.diag_hz.iter().map(|&d| 1.0 / ((d - d_min).max(0.0) + floor)).collect();
        Self { inv_diag }
    }
}

impl Preconditioner<C64> for DiagShiftPreconditioner {
    fn apply(&self, r: &[C64], z: &mut [C64]) {
        for ((zi, &ri), &inv_d) in z.iter_mut().zip(r).zip(&self.inv_diag) {
            *zi = ri.scale(inv_d);
        }
    }
}

/// Complex-damped diagonal target preconditioner `M^{-1}_i = 1 / ((d_i - target) * s - i * gamma * s)`
/// for interior Jacobi–Davidson solves; strictly positive imaginary part keeps `X^H M^{-1} X` invertible.
#[derive(Clone, Debug)]
pub struct DiagTargetPreconditioner {
    inv_diag: Vec<C64>,
}

impl DiagTargetPreconditioner {
    pub fn from_operator(op: &KronSumOperator, target_hz: f64, damping_hz: f64, inv_scale: f64) -> Self {
        let gamma = (damping_hz * inv_scale).abs().max(1.0e-6);
        let inv_diag = op
            .diag_hz
            .iter()
            .map(|&d| {
                let delta = (d - target_hz) * inv_scale;
                let denom = delta * delta + gamma * gamma;
                C64::new(delta / denom, gamma / denom)
            })
            .collect();
        Self { inv_diag }
    }
}

impl Preconditioner<C64> for DiagTargetPreconditioner {
    fn apply(&self, r: &[C64], z: &mut [C64]) {
        for ((zi, &ri), &inv_d) in z.iter_mut().zip(r).zip(&self.inv_diag) {
            *zi = inv_d * ri;
        }
    }
}
