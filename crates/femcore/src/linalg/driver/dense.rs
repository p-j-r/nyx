pub use crate::linalg::faer_glue::dense_sym_lblt_solve;
use crate::linalg::scalar::C64;

/// Dense matrix as row-major `Vec<f64>` with `n` columns, as a faer matrix.
fn to_faer(a: &[f64], nrows: usize, ncols: usize) -> faer::Mat<f64> {
    faer::Mat::from_fn(nrows, ncols, |i, j| a[i * ncols + j])
}

/// Eigen decomposition of a symmetric dense matrix (row-major, only the lower triangle is read): ascending eigenvalues and the
/// eigenvectors (`vecs[j]` is the j-th). Uses `Par::Seq` for `n <= 1024` (`ADR 11`).
pub fn dense_eigh(a: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::evd::{self_adjoint_evd, self_adjoint_evd_scratch, ComputeEigenvectors};

    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let m = faer::Mat::from_fn(
        n,
        n,
        |i, j| if i >= j { a[i * n + j] } else { a[j * n + i] },
    );
    let par = crate::linalg::faer_glue::dense_par_dim(n);
    let mut u = faer::Mat::<f64>::zeros(n, n);
    let mut s = faer::diag::Diag::<f64>::zeros(n);
    let mut mem = MemBuffer::new(self_adjoint_evd_scratch::<f64>(
        n,
        ComputeEigenvectors::Yes,
        par,
        Default::default(),
    ));
    let res = self_adjoint_evd(
        m.as_ref(),
        s.as_mut(),
        Some(u.as_mut()),
        par,
        MemStack::new(&mut mem),
        Default::default(),
    );
    crate::linalg::faer_glue::clear_upper_vector_state();
    res.map_err(|e| format!("eigendecomposition failed: {e:?}"))?;
    let vals: Vec<f64> = (0..n).map(|i| s[i]).collect();
    let vecs: Vec<Vec<f64>> = (0..n)
        .map(|j| (0..n).map(|i| u[(i, j)]).collect())
        .collect();
    Ok((vals, vecs))
}

/// Generalised symmetric-definite problem `K x = lambda M x` (dense, row-major, `M` positive definite) through the Cholesky factor
/// of `M`: ascending eigenvalues and `M`-orthonormal eigenvectors. Uses `Par::Seq` for `n <= 1024` (`ADR 11`).
pub fn dense_gen_eigh(k: &[f64], m: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::cholesky::llt::factor::{cholesky_in_place, cholesky_in_place_scratch};
    use faer::linalg::evd::{self_adjoint_evd, self_adjoint_evd_scratch, ComputeEigenvectors};

    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let par = crate::linalg::faer_glue::dense_par_dim(n);
    let mut mm = to_faer(m, n, n);
    {
        let mut llt_mem =
            MemBuffer::new(cholesky_in_place_scratch::<f64>(n, par, Default::default()));
        let res = cholesky_in_place(
            mm.as_mut(),
            Default::default(),
            par,
            MemStack::new(&mut llt_mem),
            Default::default(),
        );
        crate::linalg::faer_glue::clear_upper_vector_state();
        res.map_err(|e| format!("mass matrix is not positive definite: {e:?}"))?;
    }
    let l = mm.as_ref();
    // C = L^-1 K L^-T
    let mut c = to_faer(k, n, n);
    faer::linalg::triangular_solve::solve_lower_triangular_in_place(l, c.as_mut(), par);
    let mut ct = c.transpose().to_owned();
    faer::linalg::triangular_solve::solve_lower_triangular_in_place(l, ct.as_mut(), par);
    // symmetrise against round-off
    let cs = faer::Mat::from_fn(n, n, |i, j| 0.5 * (ct[(i, j)] + ct[(j, i)]));
    let mut u = faer::Mat::<f64>::zeros(n, n);
    let mut s = faer::diag::Diag::<f64>::zeros(n);
    {
        let mut evd_mem = MemBuffer::new(self_adjoint_evd_scratch::<f64>(
            n,
            ComputeEigenvectors::Yes,
            par,
            Default::default(),
        ));
        let res = self_adjoint_evd(
            cs.as_ref(),
            s.as_mut(),
            Some(u.as_mut()),
            par,
            MemStack::new(&mut evd_mem),
            Default::default(),
        );
        crate::linalg::faer_glue::clear_upper_vector_state();
        res.map_err(|e| format!("eigendecomposition failed: {e:?}"))?;
    }
    let vals: Vec<f64> = (0..n).map(|i| s[i]).collect();
    // x = L^-T y
    faer::linalg::triangular_solve::solve_upper_triangular_in_place(l.transpose(), u.as_mut(), par);
    crate::linalg::faer_glue::clear_upper_vector_state();
    let vecs: Vec<Vec<f64>> = (0..n)
        .map(|j| (0..n).map(|i| u[(i, j)]).collect())
        .collect();
    Ok((vals, vecs))
}

/// Thin SVD of a complex matrix given by its columns (`cols[j]` has length `n`):
/// returns `(singular_values, left_singular_vectors)` in decreasing singular-value order.
pub fn thin_svd_c64(cols: &[Vec<C64>]) -> Result<(Vec<f64>, Vec<Vec<C64>>), String> {
    if cols.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let n = cols[0].len();
    if cols.iter().any(|c| c.len() != n) {
        return Err("thin_svd_c64: all columns must have the same length".into());
    }
    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let k = cols.len();
    if n >= k {
        let mut data = Vec::with_capacity(n * k);
        for col in cols {
            data.extend_from_slice(col);
        }
        let (s, u_flat) = crate::linalg::faer_glue::thin_svd_c64(&data, n, k)
            .map_err(|e| format!("thin SVD failed: {e}"))?;
        let u_cols = (0..k)
            .map(|j| u_flat[j * n..(j + 1) * n].to_vec())
            .collect();
        Ok((s, u_cols))
    } else {
        if cols.iter().flatten().any(|v| !v.is_finite()) {
            return Err("thin SVD failed: matrix contains NaN or infinity".into());
        }
        use faer::dyn_stack::{MemBuffer, MemStack};
        use faer::linalg::svd::{svd, svd_scratch, ComputeSvdVectors};
        let m = faer::Mat::<faer::c64>::from_fn(n, k, |i, j| cols[j][i]);
        let par = crate::linalg::faer_glue::dense_par(n * k);
        let mut s_diag = faer::diag::Diag::<faer::c64>::zeros(n);
        let mut u = faer::Mat::<faer::c64>::zeros(n, n);
        let mut mem = MemBuffer::new(svd_scratch::<faer::c64>(
            n,
            k,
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
        .map_err(|_| "thin SVD failed to converge".to_string());
        crate::linalg::faer_glue::clear_upper_vector_state();
        res?;
        let s: Vec<f64> = (0..n).map(|i| s_diag[i].re).collect();
        let u_cols: Vec<Vec<C64>> = (0..n)
            .map(|j| (0..n).map(|i| u[(i, j)]).collect())
            .collect();
        Ok((s, u_cols))
    }
}

/// `(s, u_row_major, vt_row_major)` returned by [`thin_svd_f64`].
pub type ThinSvdF64 = (Vec<f64>, Vec<f64>, Vec<f64>);

/// Thin real SVD of an `nrows × ncols` row-major matrix `a = U diag(s) V^T`.
/// Returns `(s, u_row_major, vt_row_major)` where `k = nrows.min(ncols)`, `u` is `nrows × k`, and `vt` is `k × ncols`.
/// Uses `Par::Seq` for `nrows.max(ncols) <= 1024` (`ADR 11`) so results are bitwise deterministic across `NYX_THREADS`.
pub fn thin_svd_f64(a: &[f64], nrows: usize, ncols: usize) -> Result<ThinSvdF64, String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::svd::{svd, svd_scratch, ComputeSvdVectors};

    if a.len() != nrows * ncols {
        return Err(format!(
            "thin_svd_f64: expected {} elements, got {}",
            nrows * ncols,
            a.len()
        ));
    }
    if nrows == 0 || ncols == 0 {
        return Ok((Vec::new(), Vec::new(), Vec::new()));
    }
    if a.iter().any(|x| !x.is_finite()) {
        return Err("thin_svd_f64 failed: matrix contains NaN or infinity".into());
    }
    let m = to_faer(a, nrows, ncols);
    let par = crate::linalg::faer_glue::dense_par_dim(nrows.max(ncols));
    let k = nrows.min(ncols);
    let mut s_diag = faer::diag::Diag::<f64>::zeros(k);
    let mut u = faer::Mat::<f64>::zeros(nrows, k);
    let mut v = faer::Mat::<f64>::zeros(ncols, k);
    let mut mem = MemBuffer::new(svd_scratch::<f64>(
        nrows,
        ncols,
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
    .map_err(|e| format!("thin_svd_f64 failed: {e:?}"));
    crate::linalg::faer_glue::clear_upper_vector_state();
    res?;

    let s: Vec<f64> = (0..k).map(|c| s_diag[c]).collect();
    let mut u_row = vec![0.0; nrows * k];
    for i in 0..nrows {
        for c in 0..k {
            u_row[i * k + c] = u[(i, c)];
        }
    }
    let mut vt_row = vec![0.0; k * ncols];
    for c in 0..k {
        for j in 0..ncols {
            vt_row[c * ncols + j] = v[(j, c)];
        }
    }
    Ok((s, u_row, vt_row))
}

/// Moore–Penrose pseudoinverse `A^+` (`ncols × nrows` row-major) of `a` (`nrows × ncols` row-major),
/// zeroing singular values `s <= rcond * max(s)`. Uses `Par::Seq` for `nrows.max(ncols) <= 1024`.
pub fn pinv_f64(a: &[f64], nrows: usize, ncols: usize, rcond: f64) -> Result<Vec<f64>, String> {
    if !rcond.is_finite() || rcond < 0.0 {
        return Err(format!(
            "pinv_f64: rcond must be finite and >= 0, got {rcond}"
        ));
    }
    if nrows == 0 || ncols == 0 {
        if a.len() != nrows * ncols {
            return Err(format!(
                "pinv_f64: expected {} elements, got {}",
                nrows * ncols,
                a.len()
            ));
        }
        return Ok(Vec::new());
    }
    let (s, u_row, vt_row) = thin_svd_f64(a, nrows, ncols)?;
    let k = s.len();
    let s_max = s.iter().copied().fold(0.0_f64, f64::max);
    let tol = if s_max > 0.0 {
        rcond * s_max
    } else {
        f64::INFINITY
    };
    let mut out = vec![0.0; ncols * nrows];
    for c in 0..k {
        if s[c] > tol {
            let inv_s = 1.0 / s[c];
            for j in 0..ncols {
                let v_jc = vt_row[c * ncols + j] * inv_s;
                for i in 0..nrows {
                    out[j * nrows + i] += v_jc * u_row[i * k + c];
                }
            }
        }
    }
    if out.iter().any(|x| !x.is_finite()) {
        return Err("pinv_f64: non-finite result".into());
    }
    Ok(out)
}

/// `(U, s, V)` returned by [`svd_c64_dense`].
pub type DenseSvdC64 = (
    crate::linalg::dense::Dense<C64>,
    Vec<f64>,
    crate::linalg::dense::Dense<C64>,
);

/// Thin complex SVD of a `Dense<C64>` matrix (`nrows × ncols`): returns `(U, s, V)` such that
/// `A = U * diag(s) * V^H` with `U` (`nrows × k`), `s` (`k = min(nrows, ncols)` descending), and `V` (`ncols × k`).
pub fn svd_c64_dense(a: &crate::linalg::dense::Dense<C64>) -> Result<DenseSvdC64, String> {
    use crate::linalg::dense::Dense;
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::svd::{svd, svd_scratch, ComputeSvdVectors};

    let nrows = a.rows();
    let ncols = a.cols();
    if nrows == 0 || ncols == 0 {
        return Ok((Dense::zeros(nrows, 0), Vec::new(), Dense::zeros(ncols, 0)));
    }
    if a.as_slice().iter().any(|v| !v.is_finite()) {
        return Err("svd_c64_dense: matrix contains NaN or infinity".into());
    }

    let k = nrows.min(ncols);
    let m = faer::Mat::<faer::c64>::from_fn(nrows, ncols, |i, j| a[(i, j)]);
    let par = crate::linalg::faer_glue::dense_par(nrows * ncols);
    let mut s_diag = faer::diag::Diag::<faer::c64>::zeros(k);
    let mut u = faer::Mat::<faer::c64>::zeros(nrows, k);
    let mut v = faer::Mat::<faer::c64>::zeros(ncols, k);
    let mut mem = MemBuffer::new(svd_scratch::<faer::c64>(
        nrows,
        ncols,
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
    .map_err(|_| "svd_c64_dense: thin SVD failed to converge".to_string());
    crate::linalg::faer_glue::clear_upper_vector_state();
    res?;

    let u_dense = Dense::from_fn(nrows, k, |r, c| u[(r, c)]);
    let s: Vec<f64> = (0..k).map(|i| s_diag[i].re).collect();
    let v_dense = Dense::from_fn(ncols, k, |r, c| v[(r, c)]);
    if u_dense.as_slice().iter().any(|x| !x.is_finite())
        || v_dense.as_slice().iter().any(|x| !x.is_finite())
        || s.iter().any(|x| !x.is_finite())
    {
        return Err("svd_c64_dense: non-finite result".into());
    }
    Ok((u_dense, s, v_dense))
}

/// General nonsymmetric complex eigenvalues of a real `n × n` row-major matrix via `faer`.
pub fn dense_eig_f64(a: &[f64], n: usize) -> Result<Vec<C64>, String> {
    if a.len() != n * n {
        return Err(format!(
            "dense_eig_f64: expected {} elements, got {}",
            n * n,
            a.len()
        ));
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    if a.iter().any(|x| !x.is_finite()) {
        return Err("dense_eig_f64 failed: matrix contains NaN or infinity".into());
    }
    let m = to_faer(a, n, n);
    let eigs = m
        .eigenvalues()
        .map_err(|e| format!("dense_eig_f64 failed: {e:?}"));
    crate::linalg::faer_glue::clear_upper_vector_state();
    let eigs = eigs?;
    Ok(eigs.into_iter().map(|z| C64::new(z.re, z.im)).collect())
}
