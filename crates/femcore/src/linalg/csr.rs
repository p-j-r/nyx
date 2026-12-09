//! Compressed sparse row matrix over a generic [`Scalar`], plus test-problem generators.
//!
//! nyx has its own assembly types (`CCoo`/CSC); this type is the minimal interchange format
//! used by the solvers, the Matrix Market export and the tests. Convert with
//! [`Csr::from_triplets`] or [`Csr::try_new`].

use crate::linalg::linop::LinearOperator;
use crate::linalg::par;
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::CHUNK;
use std::fmt;

mod assembly;
pub use assembly::*;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CsrError {
    BadIndptr(&'static str),
    LengthMismatch,
    ColumnOutOfRange { row: usize, col: usize },
    DimensionTooLarge,
}

impl fmt::Display for CsrError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CsrError::BadIndptr(m) => write!(f, "invalid indptr: {m}"),
            CsrError::LengthMismatch => write!(f, "indices/values length does not match indptr"),
            CsrError::ColumnOutOfRange { row, col } => {
                write!(f, "column {col} out of range in row {row}")
            }
            CsrError::DimensionTooLarge => write!(f, "dimension exceeds u32 index range"),
        }
    }
}

impl std::error::Error for CsrError {}

/// CSR matrix with `u32` column indices.
///
/// The invariants checked in [`try_new`](Self::try_new) (monotone `indptr`, every column index
/// `< ncols`) justify the unchecked indexing in the SpMV kernel; the fields are private so they
/// cannot be broken afterwards.
#[derive(Debug, Clone, PartialEq)]
pub struct Csr<T: Scalar> {
    nrows: usize,
    ncols: usize,
    indptr: Vec<usize>,
    indices: Vec<u32>,
    values: Vec<T>,
}

impl<T: Scalar> Csr<T> {
    pub fn try_new(
        nrows: usize,
        ncols: usize,
        indptr: Vec<usize>,
        indices: Vec<u32>,
        values: Vec<T>,
    ) -> Result<Self, CsrError> {
        if ncols > u32::MAX as usize {
            return Err(CsrError::DimensionTooLarge);
        }
        let Some(expected_indptr_len) = nrows.checked_add(1) else {
            return Err(CsrError::DimensionTooLarge);
        };
        if indptr.len() != expected_indptr_len {
            return Err(CsrError::BadIndptr("length must be nrows + 1"));
        }
        if indptr[0] != 0 {
            return Err(CsrError::BadIndptr("must start at 0"));
        }
        for i in 0..nrows {
            if indptr[i] > indptr[i + 1] {
                return Err(CsrError::BadIndptr("must be non-decreasing"));
            }
        }
        let nnz = indptr[nrows];
        if indices.len() != nnz || values.len() != nnz {
            return Err(CsrError::LengthMismatch);
        }
        let mut bad: Option<(usize, usize)> = None;
        for (pos, &c) in indices.iter().enumerate() {
            if c as usize >= ncols {
                bad = Some((pos, c as usize));
                break;
            }
        }
        if let Some((pos, col)) = bad {
            let mut row = 0;
            while row < nrows && indptr[row + 1] <= pos {
                row += 1;
            }
            return Err(CsrError::ColumnOutOfRange { row, col });
        }
        Ok(Self {
            nrows,
            ncols,
            indptr,
            indices,
            values,
        })
    }

    /// Builds from `(row, col, value)` triplets; duplicates are summed, columns sorted.
    pub fn from_triplets(
        nrows: usize,
        ncols: usize,
        triplets: &[(usize, usize, T)],
    ) -> Result<Self, CsrError> {
        if nrows.checked_add(1).is_none() || ncols > u32::MAX as usize {
            return Err(CsrError::DimensionTooLarge);
        }
        let mut count = vec![0usize; nrows + 1];
        for &(r, c, _) in triplets {
            if r >= nrows {
                return Err(CsrError::BadIndptr("row index out of range"));
            }
            if c >= ncols {
                return Err(CsrError::ColumnOutOfRange { row: r, col: c });
            }
            count[r + 1] += 1;
        }
        for i in 0..nrows {
            count[i + 1] += count[i];
        }
        let mut next = count.clone();
        let mut entries = vec![(0u32, T::ZERO); triplets.len()];
        for &(r, c, v) in triplets {
            let cu = u32::try_from(c).map_err(|_| CsrError::DimensionTooLarge)?;
            entries[next[r]] = (cu, v);
            next[r] += 1;
        }
        let mut indptr = Vec::with_capacity(nrows + 1);
        let mut indices = Vec::with_capacity(triplets.len());
        let mut values = Vec::with_capacity(triplets.len());
        indptr.push(0);
        for r in 0..nrows {
            let row = &mut entries[count[r]..count[r + 1]];
            row.sort_by_key(|&(c, _)| c);
            let mut last: Option<u32> = None;
            for &(c, v) in row.iter() {
                if last == Some(c) {
                    *values.last_mut().unwrap() += v;
                } else {
                    indices.push(c);
                    values.push(v);
                    last = Some(c);
                }
            }
            indptr.push(indices.len());
        }
        Self::try_new(nrows, ncols, indptr, indices, values)
    }

    pub fn identity(n: usize) -> Self {
        assert!(
            n <= u32::MAX as usize,
            "Csr::identity dimension {n} overflows u32"
        );
        let indices: Vec<u32> = (0..n)
            .map(|i| u32::try_from(i).expect("u32 index"))
            .collect();
        Self::try_new(n, n, (0..=n).collect(), indices, vec![T::ONE; n]).unwrap()
    }

    pub fn nrows(&self) -> usize {
        self.nrows
    }
    pub fn ncols(&self) -> usize {
        self.ncols
    }
    pub fn nnz(&self) -> usize {
        self.values.len()
    }
    pub fn indptr(&self) -> &[usize] {
        &self.indptr
    }
    pub fn indices(&self) -> &[u32] {
        &self.indices
    }
    pub fn values(&self) -> &[T] {
        &self.values
    }

    /// Frobenius norm `‖A‖_F = (Σ |a_{ij}|²)^{1/2}` (assuming unique `(row, col)` entries).
    pub fn frobenius(&self) -> f64 {
        self.values
            .iter()
            .map(|v| v.modulus_sq())
            .sum::<f64>()
            .sqrt()
    }

    /// `(columns, values)` of one row.
    pub fn row(&self, i: usize) -> (&[u32], &[T]) {
        let r = self.indptr[i]..self.indptr[i + 1];
        (&self.indices[r.clone()], &self.values[r])
    }

    /// Columns are strictly increasing within every row.
    pub fn has_sorted_unique_rows(&self) -> bool {
        for r in 0..self.nrows {
            let (lo, hi) = (self.indptr[r], self.indptr[r + 1]);
            if hi > lo + 1 {
                for p in lo..(hi - 1) {
                    if self.indices[p] >= self.indices[p + 1] {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// Diagonal entries (zero where structurally absent).
    pub fn diagonal(&self) -> Vec<T> {
        (0..self.nrows.min(self.ncols))
            .map(|i| {
                let (c, v) = self.row(i);
                c.iter()
                    .zip(v)
                    .filter(|&(&c, _)| c as usize == i)
                    .fold(T::ZERO, |a, (_, &v)| a + v)
            })
            .collect()
    }

    /// Plain transpose `Aᵀ` (no conjugation).
    pub fn transpose(&self) -> Csr<T> {
        assert!(
            self.nrows <= u32::MAX as usize,
            "Csr::transpose nrows overflows u32"
        );
        let mut count = vec![0usize; self.ncols + 1];
        for &c in &self.indices {
            count[c as usize + 1] += 1;
        }
        for i in 0..self.ncols {
            count[i + 1] += count[i];
        }
        let mut next = count.clone();
        let mut indices = vec![0u32; self.nnz()];
        let mut values = vec![T::ZERO; self.nnz()];
        for i in 0..self.nrows {
            let iu = u32::try_from(i).expect("u32 row index");
            let (cols, vals) = self.row(i);
            for (&c, &v) in cols.iter().zip(vals) {
                let p = next[c as usize];
                next[c as usize] += 1;
                indices[p] = iu;
                values[p] = v;
            }
        }
        Self::try_new(self.ncols, self.nrows, count, indices, values).expect("valid transposed CSR")
    }

    /// `A = Aᵀ` (complex symmetric for complex scalars) up to `tol·max|a|`, pattern included.
    pub fn is_symmetric(&self, tol: f64) -> bool {
        self.matches_transpose(tol, false)
    }

    /// `A = Aᴴ` up to `tol·max|a|`.
    pub fn is_hermitian(&self, tol: f64) -> bool {
        self.matches_transpose(tol, true)
    }

    fn matches_transpose(&self, tol: f64, conj: bool) -> bool {
        if self.nrows != self.ncols {
            return false;
        }
        let t = self.transpose();
        if t.indptr != self.indptr || t.indices != self.indices {
            return false;
        }
        let scale = self.values.iter().fold(0.0f64, |m, v| m.max(v.modulus()));
        self.values
            .iter()
            .zip(&t.values)
            .all(|(a, b)| (*a - if conj { b.conj() } else { *b }).modulus() <= tol * scale)
    }

    /// Dense row-major copy (tests and tiny problems only).
    pub fn to_dense(&self) -> Vec<T> {
        let mut d = vec![T::ZERO; self.nrows * self.ncols];
        for i in 0..self.nrows {
            let (c, v) = self.row(i);
            for (&c, &v) in c.iter().zip(v) {
                d[i * self.ncols + c as usize] += v;
            }
        }
        d
    }

    /// `α·A + β·B` on the union of the two patterns.
    pub fn axpby(alpha: T, a: &Csr<T>, beta: T, b: &Csr<T>) -> Csr<T> {
        assert!(a.nrows == b.nrows && a.ncols == b.ncols);
        let mut indptr = Vec::with_capacity(a.nrows + 1);
        let (mut indices, mut values) = (Vec::new(), Vec::new());
        indptr.push(0);
        for i in 0..a.nrows {
            let ((ca, va), (cb, vb)) = (a.row(i), b.row(i));
            let (mut p, mut q) = (0, 0);
            while p < ca.len() || q < cb.len() {
                let (col, val);
                if q >= cb.len() || (p < ca.len() && ca[p] < cb[q]) {
                    (col, val) = (ca[p], alpha * va[p]);
                    p += 1;
                } else if p >= ca.len() || cb[q] < ca[p] {
                    (col, val) = (cb[q], beta * vb[q]);
                    q += 1;
                } else {
                    (col, val) = (ca[p], alpha * va[p] + beta * vb[q]);
                    p += 1;
                    q += 1;
                }
                indices.push(col);
                values.push(val);
            }
            indptr.push(indices.len());
        }
        Self::try_new(a.nrows, a.ncols, indptr, indices, values).expect("valid axpby CSR")
    }

    /// Sparse matrix product `self · other` (Gustavson's row-by-row algorithm); the result has
    /// sorted columns. Used for Galerkin coarse operators `Pᵀ A P`.
    pub fn matmul(&self, other: &Csr<T>) -> Csr<T> {
        assert_eq!(self.ncols, other.nrows, "inner dimensions differ");
        let n = other.ncols;
        let mut marker = vec![usize::MAX; n];
        let mut acc = vec![T::ZERO; n];
        let mut indptr = Vec::with_capacity(self.nrows + 1);
        let (mut indices, mut values) = (Vec::new(), Vec::new());
        indptr.push(0);
        let mut cols: Vec<u32> = Vec::new();
        for i in 0..self.nrows {
            cols.clear();
            let (ca, va) = self.row(i);
            for (&k, &a) in ca.iter().zip(va) {
                let (cb, vb) = other.row(k as usize);
                for (&j, &b) in cb.iter().zip(vb) {
                    if marker[j as usize] != i {
                        marker[j as usize] = i;
                        acc[j as usize] = a * b;
                        cols.push(j);
                    } else {
                        acc[j as usize] += a * b;
                    }
                }
            }
            cols.sort_unstable();
            for &j in &cols {
                indices.push(j);
                values.push(acc[j as usize]);
            }
            indptr.push(indices.len());
        }
        Self::try_new(self.nrows, n, indptr, indices, values).expect("valid matmul CSR")
    }

    /// Entry-wise map to another scalar type (e.g. widening a real matrix to complex).
    pub fn map<U: Scalar>(&self, f: impl Fn(T) -> U) -> Csr<U> {
        Csr {
            nrows: self.nrows,
            ncols: self.ncols,
            indptr: self.indptr.clone(),
            indices: self.indices.clone(),
            values: self.values.iter().map(|&v| f(v)).collect(),
        }
    }

    pub fn to_complex(&self) -> Csr<C64> {
        self.map(|v| v.to_c64())
    }

    /// `y[k] = (A x)[start + k]` for the rows covered by `yc`.
    #[inline(always)]
    fn rows_into(&self, start: usize, x: &[T], yc: &mut [T]) {
        let end = start + yc.len();
        assert!(end <= self.nrows && x.len() == self.ncols);
        let ip = &self.indptr[start..=end];
        let (idx, val) = (&self.indices[..], &self.values[..]);
        for i in 0..yc.len() {
            let (lo, hi) = (ip[i], ip[i + 1]);
            let mut s = T::ZERO;
            for p in lo..hi {
                // SAFETY: `try_new` guarantees `indptr` is monotone with `indptr[nrows] == nnz ==
                // indices.len() == values.len()`, so `p < nnz`; every stored column index is
                // `< ncols == x.len()` (asserted above).
                #[cfg(not(kani))]
                {
                    s += unsafe {
                        *val.get_unchecked(p) * *x.get_unchecked(*idx.get_unchecked(p) as usize)
                    };
                }
                #[cfg(kani)]
                {
                    let (v, xv) = unsafe {
                        (
                            *val.get_unchecked(p),
                            *x.get_unchecked(*idx.get_unchecked(p) as usize),
                        )
                    };
                    let _ = xv;
                    s = v;
                }
            }
            yc[i] = s;
        }
    }

    /// `y ← A x`.
    pub fn spmv(&self, x: &[T], y: &mut [T]) {
        assert_eq!(x.len(), self.ncols);
        assert_eq!(y.len(), self.nrows);
        let par = par::worth_parallel(self.nnz());
        par::for_chunks_mut(y, CHUNK, par, |c, yc| self.rows_into(c * CHUNK, x, yc));
    }

    /// `y ← y + A x`.
    pub fn spmv_acc(&self, x: &[T], y: &mut [T]) {
        assert_eq!(x.len(), self.ncols);
        assert_eq!(y.len(), self.nrows);
        for (i, yi) in y.iter_mut().enumerate() {
            let (c, v) = self.row(i);
            let mut s = T::ZERO;
            for (&j, &a) in c.iter().zip(v) {
                s += a * x[j as usize];
            }
            *yi += s;
        }
    }

    /// `y ← A x`, returning `xᴴ y` (square matrices) with the reduction fused into the product
    /// so `y` is not re-read. Equals `spmv` followed by [`crate::linalg::vecops::dotc`] bit for bit.
    pub fn spmv_dotc(&self, x: &[T], y: &mut [T]) -> T {
        assert_eq!(self.nrows, self.ncols);
        assert_eq!(x.len(), self.ncols);
        assert_eq!(y.len(), self.nrows);
        let n = self.nrows;
        let ys = par::RawCols::new(y, n, 1);
        let parts = par::chunk_map(n.div_ceil(CHUNK), par::worth_parallel(self.nnz()), |c| {
            let (s, e) = (c * CHUNK, ((c + 1) * CHUNK).min(n));
            // SAFETY: Chunk `c` owns disjoint row range `s..e` of column `0`.
            let yc = unsafe { ys.chunk_mut(0, s, e) };
            self.rows_into(s, x, yc);
            T::k_dotc(&x[s..e], yc)
        });
        #[cfg(kani)]
        {
            parts.first().copied().unwrap_or(T::ZERO)
        }
        #[cfg(not(kani))]
        {
            if parts.is_empty() {
                T::ZERO
            } else if parts.len() == 1 {
                T::ZERO + parts[0]
            } else {
                parts.into_iter().fold(T::ZERO, |a, b| a + b)
            }
        }
    }
}

impl<T: Scalar> LinearOperator<T> for Csr<T> {
    fn dim(&self) -> usize {
        assert_eq!(self.nrows, self.ncols, "operator must be square");
        self.nrows
    }
    fn apply(&self, x: &[T], y: &mut [T]) {
        self.spmv(x, y)
    }
    fn apply_dotc(&self, x: &[T], y: &mut [T]) -> T {
        self.spmv_dotc(x, y)
    }
    fn frobenius_norm(&self) -> Option<f64> {
        Some(self.frobenius())
    }
}

// ---------------------------------------------------------------------------------------
// Test problems
// ---------------------------------------------------------------------------------------

/// 1-D Laplacian `tridiag(-1, 2, -1)` of order `n`.
#[doc(hidden)]
pub fn laplacian_1d(n: usize) -> Csr<f64> {
    let mut t = Vec::with_capacity(3 * n);
    for i in 0..n {
        if i > 0 {
            t.push((i, i - 1, -1.0));
        }
        t.push((i, i, 2.0));
        if i + 1 < n {
            t.push((i, i + 1, -1.0));
        }
    }
    Csr::from_triplets(n, n, &t).unwrap()
}

/// 2-D 5-point Laplacian on an `nx × ny` grid (Dirichlet, natural ordering `i + nx·j`).
#[doc(hidden)]
pub fn laplacian_2d(nx: usize, ny: usize) -> Csr<f64> {
    let n = nx * ny;
    let mut t = Vec::with_capacity(5 * n);
    for j in 0..ny {
        for i in 0..nx {
            let p = i + nx * j;
            if j > 0 {
                t.push((p, p - nx, -1.0));
            }
            if i > 0 {
                t.push((p, p - 1, -1.0));
            }
            t.push((p, p, 4.0));
            if i + 1 < nx {
                t.push((p, p + 1, -1.0));
            }
            if j + 1 < ny {
                t.push((p, p + nx, -1.0));
            }
        }
    }
    Csr::from_triplets(n, n, &t).unwrap()
}

/// 3-D 7-point Laplacian on an `n³` grid.
#[doc(hidden)]
pub fn laplacian_3d(n: usize) -> Csr<f64> {
    let idx = |i: usize, j: usize, k: usize| i + n * (j + n * k);
    let mut t = Vec::with_capacity(7 * n * n * n);
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let p = idx(i, j, k);
                if k > 0 {
                    t.push((p, idx(i, j, k - 1), -1.0));
                }
                if j > 0 {
                    t.push((p, idx(i, j - 1, k), -1.0));
                }
                if i > 0 {
                    t.push((p, idx(i - 1, j, k), -1.0));
                }
                t.push((p, p, 6.0));
                if i + 1 < n {
                    t.push((p, idx(i + 1, j, k), -1.0));
                }
                if j + 1 < n {
                    t.push((p, idx(i, j + 1, k), -1.0));
                }
                if k + 1 < n {
                    t.push((p, idx(i, j, k + 1), -1.0));
                }
            }
        }
    }
    Csr::from_triplets(n * n * n, n * n * n, &t).unwrap()
}

/// Lumped-style SPD "mass" matrix `diag(2/3·h)` blended with off-diagonals `h/6` (1-D linear
/// finite-element mass matrix scaled by `h`), for generalised-problem tests.
#[doc(hidden)]
pub fn mass_1d(n: usize, h: f64) -> Csr<f64> {
    let mut t = Vec::with_capacity(3 * n);
    for i in 0..n {
        if i > 0 {
            t.push((i, i - 1, h / 6.0));
        }
        t.push((i, i, 4.0 * h / 6.0));
        if i + 1 < n {
            t.push((i, i + 1, h / 6.0));
        }
    }
    Csr::from_triplets(n, n, &t).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::rng::random_vector;
    use crate::linalg::vecops;

    #[test]
    fn spmv_matches_dense_and_fused_dot_is_bit_identical() {
        let a = if cfg!(miri) {
            laplacian_2d(7, 6)
        } else {
            laplacian_2d(70, 61)
        }
        .to_complex();
        let n = a.nrows();
        let (x, mut y1, mut y2) = (
            random_vector::<C64>(n, 1),
            vec![C64::ZERO; n],
            vec![C64::ZERO; n],
        );
        a.spmv(&x, &mut y1);
        let d = a.spmv_dotc(&x, &mut y2);
        assert_eq!(y1, y2);
        assert_eq!(d, vecops::dotc(&x, &y1));
        let dense = a.to_dense();
        let step = if cfg!(miri) { 7 } else { 311 };
        for i in (0..n).step_by(step) {
            let want = (0..n).fold(C64::ZERO, |s, j| s + dense[i * n + j] * x[j]);
            assert!((y1[i] - want).norm() < 1e-12);
        }
    }

    #[test]
    fn symmetry_checks_and_axpby() {
        let a = laplacian_1d(30).to_complex();
        assert!(a.is_symmetric(0.0) && a.is_hermitian(0.0));
        let b = a.map(|v| v * C64::new(0.0, 1.0)); // i·A: complex symmetric, not Hermitian
        assert!(b.is_symmetric(0.0) && !b.is_hermitian(1e-12));
        let c = Csr::axpby(C64::ONE, &a, C64::new(0.0, 1.0), &Csr::identity(30));
        assert_eq!(c.nnz(), a.nnz());
        assert_eq!(c.diagonal()[3], C64::new(2.0, 1.0));
        assert_eq!(a.transpose(), a);
    }

    #[test]
    fn matmul_matches_dense() {
        let (gx, gy) = if cfg!(miri) { (4, 3) } else { (7, 6) };
        let g = laplacian_2d(gx, gy).to_complex();
        let n = g.nrows();
        let a = Csr::axpby(C64::ONE, &g, C64::new(0.0, 0.5), &Csr::identity(n));
        let b = g.transpose();
        let c = a.matmul(&b);
        assert!(c.has_sorted_unique_rows());
        let (da, db, dc) = (a.to_dense(), b.to_dense(), c.to_dense());
        for i in 0..n {
            for j in 0..n {
                let want = (0..n).fold(C64::ZERO, |s, k| s + da[i * n + k] * db[k * n + j]);
                assert!((dc[i * n + j] - want).norm() < 1e-12);
            }
        }
    }

    #[test]
    fn triplets_sum_duplicates() {
        let m = Csr::from_triplets(2, 2, &[(0, 1, 1.0), (0, 1, 2.0), (1, 0, 4.0)]).unwrap();
        assert_eq!(m.values(), &[3.0, 4.0]);
        assert!(Csr::<f64>::from_triplets(2, 2, &[(0, 2, 1.0)]).is_err());
    }

    #[test]
    fn triplets_accessors_work() {
        let mut t = Coo::with_capacity(2, 3, 2);
        t.push(0, 2, 1.5);
        t.push(1, 0, -2.0);
        assert_eq!(t.nrows(), 2);
        assert_eq!(t.ncols(), 3);
        assert_eq!(t.rows(), &[0, 1]);
        assert_eq!(t.cols(), &[2, 0]);
        assert_eq!(t.vals(), &[1.5, -2.0]);
        let csr = t.to_csr();
        assert_eq!(csr.get(0, 2), 1.5);
        assert_eq!(csr.get(0, 99), 0.0);
    }

    #[test]
    #[should_panic]
    fn triplets_push_rejects_oob() {
        let mut t = Coo::new(2, 2);
        t.push(2, 0, 1.0);
    }

    #[test]
    #[should_panic]
    fn triplets_push_block_rejects_len_mismatch() {
        let mut t = Coo::new(3, 3);
        t.push_block(&[0, 1], &[0, 1], &[1.0, 2.0, 3.0]);
    }

    #[test]
    #[should_panic(expected = "overflows u32")]
    fn from_raw_rejects_u32_truncation() {
        let big = (1usize << 32) + 1;
        let _ = RCsr::from_raw(1, 2, vec![0, 1], vec![big], vec![1.0]);
    }

    #[test]
    #[should_panic(expected = "shape mismatch")]
    fn sum_all_rejects_shape_mismatch() {
        let a = RCsr::zeros(2, 2);
        let b = RCsr::zeros(2, 3);
        let _ = RCsr::sum_all(vec![a, b]);
    }

    #[test]
    #[should_panic(expected = "at least one part")]
    fn sum_all_rejects_empty() {
        let _ = RCsr::sum_all(Vec::<RCsr>::new());
    }

    #[test]
    fn static_pattern_batch_assembly_matches_triplets_bit_exact() {
        let nrows = 97;
        let ncols = 97;
        let nc = 140;
        let cell_dofs: Vec<Vec<u32>> = (0..nc)
            .map(|ci| {
                let base = (ci * 3) % (nrows - 8);
                vec![
                    base as u32,
                    ((base + 1) % nrows) as u32,
                    ((base + 4) % nrows) as u32,
                    ((base + 7) % nrows) as u32,
                    ((base + 1) % nrows) as u32, // intentional duplicate DOF inside cell
                ]
            })
            .collect();

        let pat = CsrPattern::from_symmetric_indexed(nrows, ncols, nc, |ci| &cell_dofs[ci]);
        let bands = CsrRowBands::new(&pat);
        let mut vals_a = vec![C64::ZERO; pat.nnz()];
        let mut vals_b = vec![C64::ZERO; pat.nnz()];

        let mut coo_a = CCoo::new(nrows, ncols);
        let mut coo_b = CCoo::new(nrows, ncols);

        let batch = static_batch_cells::<C64>(5, 2);
        let mut scratch = StaticScatterScratch::default();
        for c0 in (0..nc).step_by(batch) {
            let c1 = (c0 + batch).min(nc);
            let n_items = c1 - c0;
            let mut batch_a = vec![C64::ZERO; n_items * 25];
            let mut batch_b = vec![C64::ZERO; n_items * 25];
            let mut mat_ptrs = Vec::with_capacity(n_items + 1);
            mat_ptrs.push(0);
            let mut items = Vec::with_capacity(n_items);
            for (rel, ci) in (c0..c1).enumerate() {
                let dofs_u: Vec<usize> = cell_dofs[ci].iter().map(|&d| d as usize).collect();
                for r in 0..5 {
                    for cc in 0..5 {
                        // Make some entries exactly 0.0 to exercise zero compaction.
                        let za = if r == 2 && cc == 3 {
                            C64::ZERO
                        } else {
                            C64::new(
                                ((ci + 1) as f64) * 0.125 + (r as f64) * 0.5 - (cc as f64) * 0.25,
                                ((ci % 7) as f64) * 0.0625 + (r == cc) as u8 as f64,
                            )
                        };
                        let zb = C64::new((r + cc + 1) as f64 * 0.25, -0.5 * ((ci % 5) as f64));
                        batch_a[rel * 25 + r * 5 + cc] = za;
                        batch_b[rel * 25 + r * 5 + cc] = zb;
                    }
                }
                coo_a.push_block(&dofs_u, &dofs_u, &batch_a[rel * 25..(rel + 1) * 25]);
                coo_b.push_block(&dofs_u, &dofs_u, &batch_b[rel * 25..(rel + 1) * 25]);
                items.push((ci, rel));
                mat_ptrs.push((rel + 1) * 25);
            }
            scatter_symmetric_batch(
                &pat,
                &bands,
                &mut [&mut vals_a, &mut vals_b],
                &items,
                |ci| &cell_dofs[ci],
                &[&batch_a, &batch_b],
                &mat_ptrs,
                &mut scratch,
            );
        }

        let got_a = CCsr::from_shared_pattern(&pat, vals_a, true);
        let got_b = CCsr::from_pattern(pat, vals_b, true);
        let want_a = coo_a.to_csr();
        let want_b = coo_b.to_csr();

        assert_eq!(got_a.indptr(), want_a.indptr());
        assert_eq!(got_a.indices(), want_a.indices());
        for (g, w) in got_a.values().iter().zip(want_a.values()) {
            assert!((g - w).norm() <= 1e-14, "a mismatch {g:?} vs {w:?}");
        }
        assert_eq!(got_b.indptr(), want_b.indptr());
        assert_eq!(got_b.indices(), want_b.indices());
        for (g, w) in got_b.values().iter().zip(want_b.values()) {
            assert!((g - w).norm() <= 1e-14, "b mismatch {g:?} vs {w:?}");
        }
    }
}

#[cfg(kani)]
mod kani_proofs {
    use super::*;

    fn bounded_csr_from_symbolic(
        nrows: usize,
        ncols: usize,
        indptr: Vec<usize>,
        indices: Vec<u32>,
        values: Vec<f64>,
    ) -> Result<Csr<f64>, CsrError> {
        Csr::try_new(nrows, ncols, indptr, indices, values)
    }

    #[kani::proof]
    #[kani::unwind(4)]
    fn verify_csr_rows_into() {
        let test_try_new_only: bool = kani::any();
        if test_try_new_only {
            let nrows: usize = kani::any();
            let ncols: usize = kani::any();
            let nnz: usize = kani::any();
            let indptr_len: usize = kani::any();
            kani::assume(indptr_len <= 3);
            kani::assume(nnz <= 3);

            let indptr_raw: [usize; 3] = kani::any();
            let indices_raw: [u32; 3] = kani::any();
            let mut indptr = Vec::with_capacity(3);
            for i in 0..indptr_len {
                indptr.push(indptr_raw[i]);
            }
            let mut indices = Vec::with_capacity(3);
            let mut values = Vec::with_capacity(3);
            for i in 0..nnz {
                indices.push(indices_raw[i]);
                values.push(1.0f64);
            }

            if let Ok(csr) = bounded_csr_from_symbolic(nrows, ncols, indptr, indices, values) {
                assert_eq!(csr.nrows(), nrows);
                assert_eq!(csr.ncols(), ncols);
                assert_eq!(csr.indptr().len(), nrows + 1);
                assert_eq!(csr.indptr()[0], 0);
                assert_eq!(csr.indptr()[nrows], nnz);
            }
        } else {
            let nrows: usize = kani::any();
            let ncols: usize = kani::any();
            let nnz: usize = kani::any();
            let indptr_len: usize = kani::any();
            kani::assume(nrows <= 2);
            kani::assume(ncols <= 2);
            kani::assume(nnz <= 3);
            kani::assume(indptr_len <= 3);

            let indptr_raw: [u8; 3] = kani::any();
            let indices_raw: [u8; 3] = kani::any();
            let mut indptr = Vec::with_capacity(3);
            for i in 0..indptr_len {
                kani::assume(indptr_raw[i] <= 3);
                indptr.push(indptr_raw[i] as usize);
            }
            let mut indices = Vec::with_capacity(3);
            let mut values = Vec::with_capacity(3);
            for i in 0..nnz {
                kani::assume(indices_raw[i] <= 3);
                indices.push(indices_raw[i] as u32);
                values.push(1.0f64);
            }

            if let Ok(csr) = bounded_csr_from_symbolic(nrows, ncols, indptr, indices, values) {
                let start: usize = kani::any();
                let len: usize = kani::any();
                kani::assume(start <= nrows);
                kani::assume(len <= nrows - start);

                let mut x = Vec::with_capacity(2);
                for _ in 0..ncols {
                    x.push(1.0f64);
                }
                let mode: u8 = kani::any();
                kani::assume(mode < 3);
                match mode {
                    0 => {
                        let mut yc = Vec::with_capacity(2);
                        for _ in 0..len {
                            yc.push(0.0f64);
                        }
                        csr.rows_into(start, &x, &mut yc);
                    }
                    1 => {
                        let mut y = Vec::with_capacity(2);
                        for _ in 0..nrows {
                            y.push(0.0f64);
                        }
                        csr.spmv(&x, &mut y);
                    }
                    _ => {
                        if nrows == ncols {
                            let mut yd = Vec::with_capacity(2);
                            for _ in 0..nrows {
                                yd.push(0.0f64);
                            }
                            let _ = csr.spmv_dotc(&x, &mut yd);
                        }
                    }
                }
            }
        }
    }

    #[kani::proof]
    #[kani::unwind(4)]
    fn verify_triplets_to_csr() {
        let nrows: usize = kani::any();
        let ncols: usize = kani::any();
        let count: usize = kani::any();
        kani::assume(nrows >= 1 && nrows <= 2);
        kani::assume(ncols >= 1 && ncols <= 3);
        kani::assume(count <= 3);

        let rows_raw: [u8; 3] = kani::any();
        let cols_raw: [u8; 3] = kani::any();

        let mut triplets = Triplets::<f64>::with_capacity(nrows, ncols, 3);
        let r0 = rows_raw[0] as usize;
        let c0 = cols_raw[0] as usize;
        let r1 = rows_raw[1] as usize;
        let c1 = cols_raw[1] as usize;
        let r2 = rows_raw[2] as usize;
        let c2 = cols_raw[2] as usize;
        match count {
            0 => {}
            1 => {
                kani::assume(r0 < nrows && c0 < ncols);
                triplets.push(r0, c0, 1.0);
            }
            2 => {
                kani::assume(r0 < nrows && c0 < ncols && r1 < nrows && c1 < ncols);
                triplets.push(r0, c0, 1.0);
                triplets.push(r1, c1, 1.0);
            }
            _ => {
                kani::assume(
                    r0 < nrows
                        && c0 < ncols
                        && r1 < nrows
                        && c1 < ncols
                        && r2 < nrows
                        && c2 < ncols,
                );
                triplets.push(r0, c0, 1.0);
                triplets.push(r1, c1, 1.0);
                triplets.push(r2, c2, 1.0);
            }
        }

        let csr = triplets.to_csr();
        assert_eq!(csr.nrows(), nrows);
        assert_eq!(csr.ncols(), ncols);
        assert!(csr.has_sorted_unique_rows());
    }

    #[kani::proof]
    #[kani::unwind(5)]
    fn verify_csr_sum_all() {
        let nrows: usize = kani::any();
        let ncols: usize = kani::any();
        kani::assume(nrows >= 1 && nrows <= 2);
        kani::assume(ncols >= 1 && ncols <= 2);

        let make_valid_part = || {
            let nnz: usize = kani::any();
            kani::assume(nnz <= 2);
            let indptr = match nrows {
                1 => vec![0, nnz],
                _ => {
                    let split: usize = kani::any();
                    kani::assume(split <= nnz);
                    vec![0, split, nnz]
                }
            };
            let c0 = (kani::any::<u8>() & 1) as u32;
            let c1 = (kani::any::<u8>() & 1) as u32;
            let (indices, values) = match nnz {
                0 => (vec![], vec![]),
                1 => {
                    kani::assume((c0 as usize) < ncols);
                    (vec![c0], vec![1.0f64])
                }
                _ => {
                    kani::assume((c0 as usize) < ncols && (c1 as usize) < ncols);
                    (vec![c0, c1], vec![1.0f64, 1.0f64])
                }
            };
            Csr {
                nrows,
                ncols,
                indptr,
                indices,
                values,
            }
        };

        let single_only: bool = kani::any();
        let parts = if single_only {
            vec![make_valid_part()]
        } else {
            vec![make_valid_part(), make_valid_part()]
        };

        let summed = Csr::sum_all(parts);
        assert_eq!(summed.nrows(), nrows);
        assert_eq!(summed.ncols(), ncols);
        if !single_only {
            assert!(summed.has_sorted_unique_rows());
        }
    }
}
