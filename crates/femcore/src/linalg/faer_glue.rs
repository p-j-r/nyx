//! Everything that touches `faer`'s dense API.
//!
//! nyx pins its own faer version; if it differs from the one in this crate's `Cargo.toml`, the
//! two places to adapt are this file and `direct.rs` (sparse factorisations). The rest of the
//! crate only sees [`FaerScalar`].

use crate::linalg::dense::{Dense, DenseError};
use crate::linalg::scalar::{Scalar, C64};
use faer::traits::ComplexField;
use faer::{Mat, MatMut, Par};

/// Scalars that `faer` can handle, with the conversions to its element type (identical
/// layouts: `f64` and `Complex<f64>` are faer's own `f64` and `c64`).
pub trait FaerScalar: Scalar {
    type Elem: ComplexField<Real = f64> + Copy;
    fn to_faer(self) -> Self::Elem;
    fn from_faer(x: Self::Elem) -> Self;
    /// Identity reinterpretations of slices (implemented per type, so no `unsafe` is needed).
    fn faer_slice(s: &[Self]) -> &[Self::Elem];
    fn faer_slice_mut(s: &mut [Self]) -> &mut [Self::Elem];
}

impl FaerScalar for f64 {
    type Elem = f64;
    #[inline]
    fn to_faer(self) -> f64 {
        self
    }
    #[inline]
    fn from_faer(x: f64) -> f64 {
        x
    }
    #[inline]
    fn faer_slice(s: &[f64]) -> &[f64] {
        s
    }
    #[inline]
    fn faer_slice_mut(s: &mut [f64]) -> &mut [f64] {
        s
    }
}

impl FaerScalar for C64 {
    type Elem = faer::c64;
    #[inline]
    fn to_faer(self) -> faer::c64 {
        self
    }
    #[inline]
    fn from_faer(x: faer::c64) -> C64 {
        x
    }
    #[inline]
    fn faer_slice(s: &[C64]) -> &[faer::c64] {
        s
    }
    #[inline]
    fn faer_slice_mut(s: &mut [C64]) -> &mut [faer::c64] {
        s
    }
}

pub(crate) fn hermitian_eig<T: FaerScalar>(
    a: &Dense<T>,
) -> Result<(Vec<f64>, Dense<T>), DenseError> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::evd::{self_adjoint_evd, self_adjoint_evd_scratch, ComputeEigenvectors};

    assert_eq!(a.rows(), a.cols());
    let n = a.rows();
    if !a.is_finite() {
        return Err(DenseError::NonFinite);
    }
    if n == 0 {
        return Ok((Vec::new(), Dense::zeros(0, 0)));
    }
    // Mirror the lower triangle so the input is exactly Hermitian whatever the caller stored.
    let m = Mat::<T::Elem>::from_fn(n, n, |i, j| {
        if i >= j {
            a[(i, j)].to_faer()
        } else {
            a[(j, i)].conj().to_faer()
        }
    });
    let par = dense_par_dim(n);
    let mut u = Mat::<T::Elem>::zeros(n, n);
    let mut s = faer::diag::Diag::<T::Elem>::zeros(n);
    let mut mem = MemBuffer::new(self_adjoint_evd_scratch::<T::Elem>(
        n,
        ComputeEigenvectors::Yes,
        par,
        Default::default(),
    ));
    let evd = self_adjoint_evd(
        m.as_ref(),
        s.as_mut(),
        Some(u.as_mut()),
        par,
        MemStack::new(&mut mem),
        Default::default(),
    )
    .map_err(|_| DenseError::NoConvergence);
    clear_upper_vector_state();
    evd?;
    let w: Vec<f64> = (0..n).map(|i| Scalar::re(T::from_faer(s[i]))).collect();
    let q = Dense::from_fn(n, n, |i, j| T::from_faer(u[(i, j)]));
    Ok((w, q))
}

/// `out = src · q` on one row tile with `faer`'s matrix product, sequential (one tile is one
/// thread's unit of work). `src` is `len × nrows` and `out` is `len × ncols`, contiguous;
/// `q` is `nrows × ncols` with leading dimension `ldq`.
#[cfg(not(feature = "portable-kernels"))]
pub(crate) fn tile_mult<T: FaerScalar>(
    src: &[T],
    len: usize,
    nrows: usize,
    q: &[T],
    ldq: usize,
    ncols: usize,
    out: &mut [T],
) {
    use faer::linalg::matmul::matmul;
    use faer::{Accum, MatRef};
    let lhs = MatRef::from_column_major_slice(T::faer_slice(&src[..len * nrows]), len, nrows);
    let rhs = MatRef::from_column_major_slice_with_stride(
        T::faer_slice(&q[..ldq * (ncols - 1) + nrows]),
        nrows,
        ncols,
        ldq,
    );
    let dst =
        MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut out[..len * ncols]), len, ncols);
    matmul(
        dst,
        Accum::Replace,
        lhs,
        rhs,
        <T::Elem as faer::traits::ComplexField>::one_impl(),
        Par::Seq,
    );
    clear_upper_vector_state();
}

/// Executes `vzeroupper` where available. On the benchmark VM (Cascade Lake class), one small
/// faer GEMM made *all later* baseline-SSE code about 3.6x slower (see
/// `examples/gemm_side_effect.rs`); the cause is dirty upper vector state left by wide kernels
/// without `vzeroupper`. Called after every faer call in this crate; it costs about one cycle.
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) fn clear_upper_vector_state() {
    #[target_feature(enable = "avx")]
    fn zeroupper() {
        std::arch::x86_64::_mm256_zeroupper()
    }
    if std::arch::is_x86_feature_detected!("avx") {
        // SAFETY: AVX is available, checked just above; the instruction has no memory effects.
        unsafe { zeroupper() }
    }
}

#[cfg(not(target_arch = "x86_64"))]
#[inline]
pub(crate) fn clear_upper_vector_state() {}

/// Thin SVD of the `n × cols` complex matrix `data` (column-major, `n ≥ cols`): singular values in
/// decreasing order and the left singular vectors as an `n × cols` column-major vector.
pub(crate) fn thin_svd_c64(
    data: &[C64],
    n: usize,
    cols: usize,
) -> Result<(Vec<f64>, Vec<C64>), DenseError> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::svd::{svd, svd_scratch, ComputeSvdVectors};

    assert!(data.len() >= n * cols && n >= cols);
    if data.iter().any(|v| !v.is_finite()) {
        return Err(DenseError::NonFinite);
    }
    let m = Mat::<faer::c64>::from_fn(n, cols, |i, j| data[j * n + i]);
    let par = if n.saturating_mul(cols) <= 65_536
        || crate::linalg::direct::deterministic_factor_env()
        || crate::par::threads() <= 1
    {
        Par::Seq
    } else {
        faer::get_global_parallelism()
    };
    let mut s_diag = faer::diag::Diag::<faer::c64>::zeros(cols);
    let mut u = Mat::<faer::c64>::zeros(n, cols);
    let mut mem = MemBuffer::new(svd_scratch::<faer::c64>(
        n,
        cols,
        ComputeSvdVectors::Thin,
        ComputeSvdVectors::No,
        par,
        Default::default(),
    ));
    let res = svd(
        m.as_ref(),
        s_diag.as_mut(),
        Some(u.as_mut()),
        None,
        par,
        MemStack::new(&mut mem),
        Default::default(),
    )
    .map_err(|_| DenseError::NoConvergence);
    clear_upper_vector_state();
    res?;
    let s: Vec<f64> = (0..cols).map(|i| s_diag[i].re).collect();
    let mut out = vec![C64::ZERO; n * cols];
    for j in 0..cols {
        for i in 0..n {
            out[j * n + i] = u[(i, j)];
        }
    }
    Ok((s, out))
}

/// `(singular values, U, V)` of [`thin_svd_uv_c64`], matrices column-major.
pub type SvdUv = (Vec<f64>, Vec<C64>, Vec<C64>);

/// Thin SVD like [`thin_svd_c64`] but also returning the right singular vectors `V`
/// (`cols × cols`, column-major), so that `A = U diag(s) Vᴴ`.
pub fn thin_svd_uv_c64(data: &[C64], n: usize, cols: usize) -> Result<SvdUv, DenseError> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::svd::{svd, svd_scratch, ComputeSvdVectors};

    assert!(data.len() >= n * cols && n >= cols);
    if data.iter().any(|v| !v.is_finite()) {
        return Err(DenseError::NonFinite);
    }
    let m = Mat::<faer::c64>::from_fn(n, cols, |i, j| data[j * n + i]);
    let par = if n.saturating_mul(cols) <= 65_536
        || crate::linalg::direct::deterministic_factor_env()
        || crate::par::threads() <= 1
    {
        Par::Seq
    } else {
        faer::get_global_parallelism()
    };
    let mut s_diag = faer::diag::Diag::<faer::c64>::zeros(cols);
    let mut u = Mat::<faer::c64>::zeros(n, cols);
    let mut v = Mat::<faer::c64>::zeros(cols, cols);
    let mut mem = MemBuffer::new(svd_scratch::<faer::c64>(
        n,
        cols,
        ComputeSvdVectors::Thin,
        ComputeSvdVectors::Thin,
        par,
        Default::default(),
    ));
    let res = svd(
        m.as_ref(),
        s_diag.as_mut(),
        Some(u.as_mut()),
        Some(v.as_mut()),
        par,
        MemStack::new(&mut mem),
        Default::default(),
    )
    .map_err(|_| DenseError::NoConvergence);
    clear_upper_vector_state();
    res?;
    let s: Vec<f64> = (0..cols).map(|i| s_diag[i].re).collect();
    let mut uo = vec![C64::ZERO; n * cols];
    let mut vo = vec![C64::ZERO; cols * cols];
    for j in 0..cols {
        for i in 0..n {
            uo[j * n + i] = u[(i, j)];
        }
        for i in 0..cols {
            vo[j * cols + i] = v[(i, j)];
        }
    }
    Ok((s, uo, vo))
}

/// Generalised eigendecomposition `A x = λ B x` of small dense complex matrices. Eigenvalues with
/// `β = 0` (infinite) are returned as `NaN`.
pub fn generalized_eig_c64(
    a: &Dense<C64>,
    b: &Dense<C64>,
) -> Result<(Vec<C64>, Dense<C64>), DenseError> {
    let n = a.rows();
    assert!(a.cols() == n && b.rows() == n && b.cols() == n);
    if n == 0 {
        return Ok((Vec::new(), Dense::zeros(0, 0)));
    }
    if !a.is_finite() || !b.is_finite() {
        return Err(DenseError::NonFinite);
    }
    if n == 1 {
        // faer 0.24.4's generalised eigensolver panics on a 1×1 pencil (scratch sizing), so the
        // trivial case is handled here.
        let lam = if b[(0, 0)].norm() == 0.0 {
            C64::new(f64::NAN, f64::NAN)
        } else {
            a[(0, 0)] / b[(0, 0)]
        };
        return Ok((vec![lam], Dense::identity(1)));
    }
    use faer::diag::Diag;
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::gevd::{gevd_cplx, gevd_scratch, ComputeEigenvectors};
    let par = dense_par_dim(n);
    let mut fa = Mat::<faer::c64>::from_fn(n, n, |i, j| a[(i, j)]);
    let mut fb = Mat::<faer::c64>::from_fn(n, n, |i, j| b[(i, j)]);
    let mut alpha = Diag::<faer::c64>::zeros(n);
    let mut beta = Diag::<faer::c64>::zeros(n);
    let mut ur = Mat::<faer::c64>::identity(n, n);
    let mut mem = MemBuffer::new(gevd_scratch::<faer::c64>(
        n,
        ComputeEigenvectors::No,
        ComputeEigenvectors::Yes,
        par,
        Default::default(),
    ));
    let res = gevd_cplx(
        fa.as_mut(),
        fb.as_mut(),
        alpha.as_mut(),
        beta.as_mut(),
        None,
        Some(ur.as_mut()),
        par,
        MemStack::new(&mut mem),
        Default::default(),
    );
    clear_upper_vector_state();
    res.map_err(|_| DenseError::NoConvergence)?;
    let lam = (0..n)
        .map(|i| {
            let (x, y) = (alpha[i], beta[i]);
            if y.norm() == 0.0 {
                C64::new(f64::NAN, f64::NAN)
            } else {
                x / y
            }
        })
        .collect();
    Ok((lam, Dense::from_fn(n, n, |i, j| ur[(i, j)])))
}

// ---- dense kernels of the low-rank multifrontal solver (`blr.rs`) ---------------------------------------

/// Dimension threshold up to which small-to-medium dense eigensolves, LU, triangular solves, and GEMMs stay
/// strictly `Par::Seq` so they are bit-identical across `NYX_THREADS` (`ADR 11`) and avoid Rayon barrier overhead.
pub(crate) const SMALL_DENSE_SEQ_N: usize = 128;

/// Parallelism for a dense `n × n` decomposition (`n <= 128`, `NYX_FACTOR_THREADS=1`, or
/// `NYX_DETERMINISTIC_FACTOR=1` stays strictly `Par::Seq`).
#[inline]
pub(crate) fn dense_par_dim(n: usize) -> Par {
    if n <= SMALL_DENSE_SEQ_N
        || crate::linalg::direct::deterministic_factor_env()
        || crate::par::factor_threads() <= 1
        || crate::par::threads() <= 1
    {
        Par::Seq
    } else {
        faer::get_global_parallelism()
    }
}

/// Parallelism for dense BLR/SVD work of size `work` (`<= 128 × 128`, `NYX_FACTOR_THREADS=1`, or
/// `NYX_DETERMINISTIC_FACTOR=1` stays strictly `Par::Seq`).
#[inline]
pub(crate) fn dense_par(work: usize) -> Par {
    if work <= SMALL_DENSE_SEQ_N * SMALL_DENSE_SEQ_N
        || crate::linalg::direct::deterministic_factor_env()
        || crate::par::factor_threads() <= 1
        || crate::par::threads() <= 1
    {
        Par::Seq
    } else {
        faer::get_global_parallelism()
    }
}

/// In-place LU with partial pivoting of the `n × n` column-major matrix `a` (unit lower `L` below the diagonal, `U`
/// on and above it). Returns `perm` with `(P A)[i, :] = A[perm[i], :]`, or `None` for an exactly singular or
/// non-finite pivot.
pub(crate) fn dense_lu<T: FaerScalar>(a: &mut [T], n: usize) -> Option<Vec<usize>> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::lu::partial_pivoting::factor::{lu_in_place, lu_in_place_scratch};
    if n == 0 {
        return Some(Vec::new());
    }
    let par = dense_par(n * n);
    let (mut perm, mut inv) = (vec![0usize; n], vec![0usize; n]);
    let mut mem = MemBuffer::new(lu_in_place_scratch::<usize, T::Elem>(
        n,
        n,
        par,
        Default::default(),
    ));
    let m = MatMut::from_column_major_slice_mut(T::faer_slice_mut(a), n, n);
    let _ = lu_in_place(
        m,
        &mut perm,
        &mut inv,
        par,
        MemStack::new(&mut mem),
        Default::default(),
    );
    clear_upper_vector_state();
    if (0..n).any(|i| {
        let d = a[i * n + i];
        d == T::ZERO || !d.is_finite()
    }) {
        return None;
    }
    Some(perm)
}

/// Solves `A X = B` for column-major `n × n` `a` and `n × nrhs` `b` (overwritten in place with `X`)
/// using [`dense_lu`] and triangular back-substitution; returns `false` if `a` is singular or non-finite.
pub(crate) fn dense_lu_solve<T: FaerScalar>(a: &[T], n: usize, b: &mut [T], nrhs: usize) -> bool {
    assert!(a.len() >= n * n && b.len() >= n * nrhs);
    if n == 0 || nrhs == 0 {
        return true;
    }
    if !a[..n * n].iter().all(|v| v.is_finite()) || !b[..n * nrhs].iter().all(|v| v.is_finite()) {
        return false;
    }
    let mut lu = a[..n * n].to_vec();
    let Some(perm) = dense_lu(&mut lu, n) else {
        return false;
    };
    let mut row_tmp = vec![T::ZERO; n];
    for c in 0..nrhs {
        let col = &mut b[c * n..(c + 1) * n];
        for i in 0..n {
            row_tmp[i] = col[perm[i]];
        }
        col.copy_from_slice(&row_tmp);
    }
    let par = dense_par(n * nrhs);
    let lu_ref = faer::MatRef::from_column_major_slice(T::faer_slice(&lu), n, n);
    let mut b_mut =
        MatMut::from_column_major_slice_mut(T::faer_slice_mut(&mut b[..n * nrhs]), n, nrhs);
    faer::linalg::triangular_solve::solve_unit_lower_triangular_in_place(
        lu_ref,
        b_mut.as_mut(),
        par,
    );
    faer::linalg::triangular_solve::solve_upper_triangular_in_place(lu_ref, b_mut, par);
    clear_upper_vector_state();
    b[..n * nrhs].iter().all(|v| v.is_finite())
}

/// Solves `A X = B` for column-major `n × n` real symmetric or complex-symmetric
/// (`A = A^T != A^H`) matrix `a` (only the lower triangle `i >= j` is read) and
/// `n × nrhs` right-hand side `b` (overwritten in place with `X`) using non-conjugate
/// Bunch–Kaufman `P^T L B L^T P = A`.
///
/// Returns `false` if `a` or `b` contains non-finite entries or if a singular pivot is encountered.
pub fn dense_sym_lblt_solve<T: Scalar>(a: &[T], n: usize, b: &mut [T], nrhs: usize) -> bool {
    assert!(a.len() >= n * n && b.len() >= n * nrhs);
    if n == 0 || nrhs == 0 {
        return true;
    }
    if !a[..n * n].iter().all(|v| v.is_finite()) || !b[..n * nrhs].iter().all(|v| v.is_finite()) {
        return false;
    }

    let mut fac = a[..n * n].to_vec();
    let mut subdiag = vec![T::ZERO; n];
    let mut perm_fwd = vec![0u32; n];
    let mut perm_inv = vec![0u32; n];
    if crate::linalg::direct::dense_sym_lblt(
        &mut fac,
        n,
        &mut subdiag,
        &mut perm_fwd,
        &mut perm_inv,
        0,
    )
    .is_err()
    {
        return false;
    }

    let mut work = vec![T::ZERO; n];
    for col_idx in 0..nrhs {
        let rhs_col = &mut b[col_idx * n..(col_idx + 1) * n];
        for i in 0..n {
            work[i] = rhs_col[perm_fwd[i] as usize];
        }

        // 1. Forward solve: L y = P b (unit lower triangular, no conjugation).
        for j in 0..n {
            let xj = work[j];
            if xj != T::ZERO {
                let col_j = j * n;
                for i in (j + 1)..n {
                    work[i] -= fac[col_j + i] * xj;
                }
            }
        }

        // 2. Block-diagonal solve: B z = y (1×1 and 2×2 non-conjugate symmetric pivots).
        let mut k = 0usize;
        while k < n {
            let b21 = subdiag[k];
            if b21 == T::ZERO {
                let d = fac[k * n + k];
                if d.modulus() == 0.0 || !d.is_finite() {
                    return false;
                }
                work[k] = work[k] / d;
                k += 1;
            } else {
                let b11 = fac[k * n + k];
                let b22 = fac[(k + 1) * n + k + 1];
                let det = b11 * b22 - b21 * b21;
                if det.modulus() == 0.0 || !det.is_finite() {
                    return false;
                }
                let inv_det = T::ONE / det;
                let y0 = work[k];
                let y1 = work[k + 1];
                work[k] = (b22 * y0 - b21 * y1) * inv_det;
                work[k + 1] = (b11 * y1 - b21 * y0) * inv_det;
                k += 2;
            }
        }

        // 3. Backward solve: L^T w = z (unit upper triangular, plain transpose, no conjugation).
        for j in (0..n).rev() {
            let col_j = j * n;
            let mut sum = work[j];
            for i in (j + 1)..n {
                sum -= fac[col_j + i] * work[i];
            }
            work[j] = sum;
        }

        // 4. Inverse permutation: x = P^T w.
        for i in 0..n {
            rhs_col[perm_fwd[i] as usize] = work[i];
        }
    }

    b[..n * nrhs].iter().all(|v| v.is_finite())
}

/// `B ← L⁻¹ B` with the unit lower triangle of the packed `n × n` matrix `lu`; `B` is `n × k` column-major.
pub(crate) fn solve_unit_lower<T: FaerScalar>(lu: &[T], n: usize, b: &mut [T], k: usize) {
    if n == 0 || k == 0 {
        return;
    }
    let l = faer::MatRef::from_column_major_slice(T::faer_slice(lu), n, n);
    let bm = MatMut::from_column_major_slice_mut(T::faer_slice_mut(b), n, k);
    faer::linalg::triangular_solve::solve_unit_lower_triangular_in_place(l, bm, dense_par(n * k));
    clear_upper_vector_state();
}

/// `B ← B U⁻¹` with the upper triangle of the packed `n × n` matrix `lu`; `B` is `r × n` column-major.
pub(crate) fn solve_upper_right<T: FaerScalar>(lu: &[T], n: usize, b: &mut [T], r: usize) {
    if n == 0 || r == 0 {
        return;
    }
    // B U⁻¹ = (U⁻ᵀ Bᵀ)ᵀ : lower-triangular solve with the transposed view of U
    let u = faer::MatRef::from_column_major_slice(T::faer_slice(lu), n, n);
    let bm = MatMut::from_column_major_slice_mut(T::faer_slice_mut(b), r, n);
    faer::linalg::triangular_solve::solve_lower_triangular_in_place(
        u.transpose(),
        bm.transpose_mut(),
        dense_par(n * r),
    );
    clear_upper_vector_state();
}

/// `C -= A B` for column-major `A: m × k`, `B: k × n`, `C: m × n` (all contiguous).
pub(crate) fn gemm_sub<T: FaerScalar>(c: &mut [T], a: &[T], b: &[T], m: usize, n: usize, k: usize) {
    use faer::linalg::matmul::matmul;
    use faer::Accum;
    use faer::MatRef;
    if m == 0 || n == 0 || k == 0 {
        return;
    }
    let am = MatRef::from_column_major_slice(T::faer_slice(a), m, k);
    let bm = MatRef::from_column_major_slice(T::faer_slice(b), k, n);
    let cm = MatMut::from_column_major_slice_mut(T::faer_slice_mut(c), m, n);
    matmul(
        cm,
        Accum::Add,
        am,
        bm,
        T::to_faer(-T::ONE),
        dense_par(m * n),
    );
    clear_upper_vector_state();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generalized_eig_handles_tiny_pencils() {
        for n in 1..=5usize {
            let a = Dense::from_fn(n, n, |i, j| {
                C64::new(
                    (i + 2 * j) as f64 + if i == j { 3.0 } else { 0.0 },
                    (i as f64 - j as f64) * 0.1,
                )
            });
            let b = Dense::from_fn(n, n, |i, j| {
                if i == j {
                    C64::new(1.0 + i as f64, 0.2)
                } else {
                    C64::new(0.1, 0.0)
                }
            });
            let (lam, x) = generalized_eig_c64(&a, &b).unwrap();
            for k in 0..n {
                // A x = λ B x
                for i in 0..n {
                    let ax = (0..n).fold(C64::ZERO, |s, j| s + a[(i, j)] * x[(j, k)]);
                    let bx = (0..n).fold(C64::ZERO, |s, j| s + b[(i, j)] * x[(j, k)]);
                    assert!(
                        (ax - lam[k] * bx).norm() < 1e-10 * (1.0 + ax.norm()),
                        "n={n} k={k}"
                    );
                }
            }
        }
    }

    #[test]
    fn dense_lu_solve_handles_row_pivoting_and_multiple_rhs() {
        let n = 3;
        // Column-major matrix requiring row swaps: [[0, 2, 1], [1, -1, 3], [4, 1, -2]]
        let a = vec![
            C64::new(0.0, 0.0),
            C64::new(1.0, 0.0),
            C64::new(4.0, 0.0),
            C64::new(2.0, 0.0),
            C64::new(-1.0, 0.0),
            C64::new(1.0, 0.0),
            C64::new(1.0, 0.5),
            C64::new(3.0, -0.2),
            C64::new(-2.0, 0.1),
        ];
        let x_true = [
            C64::new(1.5, -0.2),
            C64::new(-0.7, 0.4),
            C64::new(2.1, 0.9),
            C64::new(-1.0, 0.3),
            C64::new(0.5, -1.2),
            C64::new(3.0, 0.1),
        ];
        let mut b = vec![C64::ZERO; n * 2];
        for c in 0..2 {
            for i in 0..n {
                b[c * n + i] = (0..n).fold(C64::ZERO, |s, j| s + a[j * n + i] * x_true[c * n + j]);
            }
        }
        assert!(dense_lu_solve(&a, n, &mut b, 2));
        for (got, want) in b.iter().zip(&x_true) {
            assert!((got - want).norm() < 1e-12, "got {got} vs {want}");
        }
        let singular = vec![C64::ZERO; n * n];
        let mut rhs = vec![C64::ONE; n];
        assert!(!dense_lu_solve(&singular, n, &mut rhs, 1));
    }

    #[test]
    fn dense_sym_lblt_solve_handles_indefinite_complex_sym_and_2x2_pivots() {
        // 1. Indefinite complex-symmetric (A = A^T != A^H) multi-RHS system vs dense_lu_solve
        let n = 6usize;
        let mut a = vec![C64::ZERO; n * n];
        for j in 0..n {
            for i in j..n {
                let v = if i == j {
                    let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
                    C64::new(sign * (0.4 + 0.3 * i as f64), 0.7 - 0.25 * i as f64)
                } else {
                    C64::new(
                        ((i + 1) as f64 * 0.43 + (j + 1) as f64 * 0.19).sin(),
                        ((i + 2 * j) as f64 * 0.31).cos() * 0.8,
                    )
                };
                a[j * n + i] = v;
                a[i * n + j] = v; // symmetric A = A^T (NOT Hermitian!)
            }
        }
        let nrhs = 3usize;
        let mut x_true = vec![C64::ZERO; n * nrhs];
        for c in 0..nrhs {
            for i in 0..n {
                x_true[c * n + i] = C64::new(
                    ((i + 1) as f64 * 0.7 + c as f64 * 1.1).cos(),
                    ((i + 1) as f64 * 0.3 - c as f64 * 0.5).sin(),
                );
            }
        }
        let mut b_orig = vec![C64::ZERO; n * nrhs];
        for c in 0..nrhs {
            for i in 0..n {
                b_orig[c * n + i] =
                    (0..n).fold(C64::ZERO, |s, j| s + a[j * n + i] * x_true[c * n + j]);
            }
        }
        let mut b_lblt = b_orig.clone();
        let mut b_lu = b_orig.clone();
        assert!(dense_sym_lblt_solve(&a, n, &mut b_lblt, nrhs));
        assert!(dense_lu_solve(&a, n, &mut b_lu, nrhs));
        for idx in 0..n * nrhs {
            assert!(
                (b_lblt[idx] - b_lu[idx]).norm() < 1.0e-12,
                "complex-sym mismatch vs LU at {idx}: got {}, lu {}",
                b_lblt[idx],
                b_lu[idx]
            );
            assert!(
                (b_lblt[idx] - x_true[idx]).norm() < 1.0e-12,
                "complex-sym mismatch vs x_true at {idx}: got {}, want {}",
                b_lblt[idx],
                x_true[idx]
            );
        }

        // 2. 2x2 Bunch-Kaufman pivot stress cases (zero diagonal, huge off-diagonal, both adjacent and swapped)
        let stress_cases: [Vec<C64>; 2] = [
            // Case A: zero diagonal with huge off-diagonal at (0, 1)
            vec![
                C64::new(0.0, 0.0),
                C64::new(1.0e12, 5.0e11),
                C64::new(1.0, -2.0),
                C64::new(1.0e12, 5.0e11),
                C64::new(0.0, 0.0),
                C64::new(2.0, 3.0),
                C64::new(1.0, -2.0),
                C64::new(2.0, 3.0),
                C64::new(3.0, -4.0),
            ],
            // Case B: zero diagonal at (0, 0) & (2, 2) with huge off-diagonal at (0, 2) forcing swap + 2x2 pivot
            vec![
                C64::new(0.0, 0.0),
                C64::new(1.0, 1.0),
                C64::new(1.0e12, -2.0e11),
                C64::new(0.5, -0.3),
                C64::new(1.0, 1.0),
                C64::new(4.0, -1.0),
                C64::new(2.0, 1.0),
                C64::new(-1.0, 0.5),
                C64::new(1.0e12, -2.0e11),
                C64::new(2.0, 1.0),
                C64::new(0.0, 0.0),
                C64::new(3.0, -1.0),
                C64::new(0.5, -0.3),
                C64::new(-1.0, 0.5),
                C64::new(3.0, -1.0),
                C64::new(-2.0, 3.0),
            ],
        ];
        for (case_idx, mat) in stress_cases.iter().enumerate() {
            let m = if case_idx == 0 { 3 } else { 4 };
            let x_want: Vec<C64> = (0..m * 2)
                .map(|idx| C64::new(0.5 + 0.2 * idx as f64, -0.3 + 0.1 * idx as f64))
                .collect();
            let mut rhs = vec![C64::ZERO; m * 2];
            for c in 0..2 {
                for i in 0..m {
                    rhs[c * m + i] =
                        (0..m).fold(C64::ZERO, |s, j| s + mat[j * m + i] * x_want[c * m + j]);
                }
            }
            let mut rhs_lu = rhs.clone();
            assert!(
                dense_sym_lblt_solve(mat, m, &mut rhs, 2),
                "2x2 stress case {case_idx} failed"
            );
            assert!(dense_lu_solve(mat, m, &mut rhs_lu, 2));
            for i in 0..m * 2 {
                assert!(
                    (rhs[i] - rhs_lu[i]).norm() < 1.0e-12 * rhs_lu[i].norm().max(1.0),
                    "2x2 stress case {case_idx} mismatch vs LU at {i}: {} vs {}",
                    rhs[i],
                    rhs_lu[i]
                );
                assert!(
                    (rhs[i] - x_want[i]).norm() < 1.0e-12 * x_want[i].norm().max(1.0),
                    "2x2 stress case {case_idx} mismatch vs x_want at {i}: {} vs {}",
                    rhs[i],
                    x_want[i]
                );
            }
        }

        // 3. Real symmetric indefinite (f64) and singular guard
        let a_real = [0.0_f64, 5.0, -1.0, 5.0, 0.0, 2.0, -1.0, 2.0, 3.0];
        let x_real = [1.0_f64, -2.0, 0.5];
        let mut b_real = [
            a_real[0] * x_real[0] + a_real[3] * x_real[1] + a_real[6] * x_real[2],
            a_real[1] * x_real[0] + a_real[4] * x_real[1] + a_real[7] * x_real[2],
            a_real[2] * x_real[0] + a_real[5] * x_real[1] + a_real[8] * x_real[2],
        ];
        assert!(dense_sym_lblt_solve(&a_real, 3, &mut b_real, 1));
        for i in 0..3 {
            assert!((b_real[i] - x_real[i]).abs() < 1.0e-12);
        }
        let singular = vec![C64::ZERO; 9];
        let mut rhs_sing = vec![C64::ONE; 3];
        assert!(!dense_sym_lblt_solve(&singular, 3, &mut rhs_sing, 1));
    }

    #[test]
    fn svd_and_gevd_are_bit_identical_for_small_dims() {
        let n = 48usize;
        let cols = 16usize;
        let a_col: Vec<C64> = (0..n * cols)
            .map(|idx| {
                let r = (idx % n) as f64;
                let c = (idx / n) as f64;
                C64::new(((r + 1.0) * (c + 0.5)).sin(), ((r - c) * 0.37).cos())
            })
            .collect();
        let mat_a = Dense::from_fn(n, n, |i, j| {
            let d = if i == j { 3.5 + 0.1 * i as f64 } else { 0.0 };
            C64::new(
                d + 0.05 * (((i * 17 + j * 31) as f64) * 0.13).sin(),
                0.03 * (((i as isize * 11 - j as isize * 23) as f64) * 0.25).cos(),
            )
        });
        let mat_b = Dense::from_fn(n, n, |i, j| {
            let d = if i == j { 2.0 + 0.05 * i as f64 } else { 0.0 };
            C64::new(
                d + 0.02 * (((i * 19 + j * 7) as f64) * 0.17).cos(),
                0.01 * (((i * 13 + j * 29) as f64) * 0.19).sin(),
            )
        });

        let (s1, u1, v1) = thin_svd_uv_c64(&a_col, n, cols).unwrap();
        let (l1, x1) = generalized_eig_c64(&mat_a, &mat_b).unwrap();
        assert!(
            l1.iter().all(|v| v.is_finite()),
            "unexpected non-finite gevd eigenvalue: {l1:?}"
        );

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let ((s4, u4, v4), (l4, x4)) = pool.install(|| {
            (
                thin_svd_uv_c64(&a_col, n, cols).unwrap(),
                generalized_eig_c64(&mat_a, &mat_b).unwrap(),
            )
        });

        for (a, b) in s1.iter().zip(&s4) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in u1.iter().zip(&u4) {
            assert_eq!(a.re.to_bits(), b.re.to_bits());
            assert_eq!(a.im.to_bits(), b.im.to_bits());
        }
        for (a, b) in v1.iter().zip(&v4) {
            assert_eq!(a.re.to_bits(), b.re.to_bits());
            assert_eq!(a.im.to_bits(), b.im.to_bits());
        }
        for (a, b) in l1.iter().zip(&l4) {
            assert_eq!(a.re.to_bits(), b.re.to_bits());
            assert_eq!(a.im.to_bits(), b.im.to_bits());
        }
        for i in 0..n {
            for j in 0..n {
                assert_eq!(x1[(i, j)].re.to_bits(), x4[(i, j)].re.to_bits());
                assert_eq!(x1[(i, j)].im.to_bits(), x4[(i, j)].im.to_bits());
            }
        }
    }
}
