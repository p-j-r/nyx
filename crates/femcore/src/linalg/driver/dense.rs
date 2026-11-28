use crate::linalg::scalar::C64;

/// Dense matrix as row-major `Vec<f64>` with `n` columns, as a faer matrix.
fn to_faer(a: &[f64], nrows: usize, ncols: usize) -> faer::Mat<f64> {
    faer::Mat::from_fn(nrows, ncols, |i, j| a[i * ncols + j])
}

/// Eigen decomposition of a symmetric dense matrix (row-major, only the lower triangle is read): ascending eigenvalues and the
/// eigenvectors (`vecs[j]` is the j-th). Uses `Par::Seq` for `n <= 512` (`ADR 11`).
pub fn dense_eigh(a: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::evd::{ComputeEigenvectors, self_adjoint_evd, self_adjoint_evd_scratch};

    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let m = faer::Mat::from_fn(n, n, |i, j| if i >= j { a[i * n + j] } else { a[j * n + i] });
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
    let vecs: Vec<Vec<f64>> = (0..n).map(|j| (0..n).map(|i| u[(i, j)]).collect()).collect();
    Ok((vals, vecs))
}

/// Generalised symmetric-definite problem `K x = lambda M x` (dense, row-major, `M` positive definite) through the Cholesky factor
/// of `M`: ascending eigenvalues and `M`-orthonormal eigenvectors. Uses `Par::Seq` for `n <= 512` (`ADR 11`).
pub fn dense_gen_eigh(k: &[f64], m: &[f64], n: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::cholesky::llt::factor::{cholesky_in_place, cholesky_in_place_scratch};
    use faer::linalg::evd::{ComputeEigenvectors, self_adjoint_evd, self_adjoint_evd_scratch};

    if n == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let par = crate::linalg::faer_glue::dense_par_dim(n);
    let mut mm = to_faer(m, n, n);
    {
        let mut llt_mem = MemBuffer::new(cholesky_in_place_scratch::<f64>(n, par, Default::default()));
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
    let vecs: Vec<Vec<f64>> = (0..n).map(|j| (0..n).map(|i| u[(i, j)]).collect()).collect();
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
        let (s, u_flat) =
            crate::linalg::faer_glue::thin_svd_c64(&data, n, k).map_err(|e| format!("thin SVD failed: {e}"))?;
        let u_cols = (0..k).map(|j| u_flat[j * n..(j + 1) * n].to_vec()).collect();
        Ok((s, u_cols))
    } else {
        if cols.iter().flatten().any(|v| !v.is_finite()) {
            return Err("thin SVD failed: matrix contains NaN or infinity".into());
        }
        use faer::dyn_stack::{MemBuffer, MemStack};
        use faer::linalg::svd::{ComputeSvdVectors, svd, svd_scratch};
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
        let u_cols: Vec<Vec<C64>> = (0..n).map(|j| (0..n).map(|i| u[(i, j)]).collect()).collect();
        Ok((s, u_cols))
    }
}
