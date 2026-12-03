//! Eigenvalue sensitivities and mode tracking (port item N3; groundwork for the optimisation of
//! item O1).
//!
//! **Derivatives.** For a simple eigenvalue of `A(p) x = λ B(p) x` with right vector `x` and left
//! vector `y` (`yᴴ A = λ yᴴ B`),
//!
//! ```text
//! dλ/dp = yᴴ (A' − λ B') x / (yᴴ B x).
//! ```
//!
//! For a nonlinear problem `T(λ; p) x = 0` (the split form of [`crate::linalg::nep`], including the quadratic
//! `λ²M + λC + K`): `dλ/dp = − yᴴ (∂T/∂p) x / (yᴴ T'(λ) x)` with `T'(λ) = Σ f_j'(λ) A_j`.
//! The cost is one left-vector solve per eigenpair plus a few sparse products *per parameter*, so the
//! gradient of an eigenvalue objective with many design parameters is cheap (the adjoint property).
//! Left vectors come from [`left_eigenvector`] (inverse iteration on the conjugate transpose, one
//! factorisation) or are free for symmetric structure: `y = x` (Hermitian, `B` Hermitian) and `y = x̄`
//! (complex symmetric, `A` and `B` symmetric).
//!
//! **Tracking.** [`match_modes`] assigns the modes of the new parameter value to the modes of the
//! previous one by maximal `B`-weighted overlap `|x_oldᴴ B x_new|² / (‖x_old‖_B² ‖x_new‖_B²)` with the
//! Hungarian algorithm, and flags assignments whose overlap is low or ambiguous (crossings).

use crate::linalg::csr::Csr;
use crate::linalg::dense::Dense;
use crate::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver, SolverError};
use crate::linalg::faer_glue::generalized_eig_c64;
use crate::linalg::nep::NonlinearEigenProblem;
use crate::linalg::rng::random_vector;
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::{dotc, norm2};

fn conj_transpose(a: &Csr<C64>) -> Csr<C64> {
    a.transpose().map(|v| v.conj())
}

/// Left eigenvector of `A x = λ B x`: `Aᴴ y = λ̄ Bᴴ y`, by inverse iteration with the
/// factorisation of `Aᴴ − σ̄ Bᴴ` at a shift slightly off `λ` (relative `1e-6`), starting from `start` (e.g. the
/// right vector, which is already a good guess for nearly normal problems).
pub fn left_eigenvector(
    a: &Csr<C64>,
    b: Option<&Csr<C64>>,
    lambda: C64,
    start: &[C64],
    iterations: usize,
) -> Result<Vec<C64>, SolverError> {
    let n = a.nrows();
    let ah = conj_transpose(a);
    let bh = b.map(conj_transpose);
    let sigma = lambda + C64::new(1e-6 * lambda.norm().max(1.0), 1e-6 * lambda.norm().max(1.0));
    let mut fac = ShiftedFactorization::new(&ah, bh.as_ref(), Definiteness::General)?;
    fac.set_shift(sigma.conj())?;
    let mut y = if start.len() == n {
        start.to_vec()
    } else {
        random_vector::<C64>(n, 0x1EF7)
    };
    for _ in 0..iterations.max(1) {
        // y ← (Aᴴ − σ̄Bᴴ)⁻¹ Bᴴ y
        let mut rhs = match &bh {
            Some(bh) => {
                let mut t = vec![C64::ZERO; n];
                bh.spmv(&y, &mut t);
                t
            }
            None => y.clone(),
        };
        fac.solve_block_in_place(&mut rhs, 1)?;
        let nr = norm2(&rhs);
        y = rhs.into_iter().map(|v| v.scale(1.0 / nr)).collect();
    }
    Ok(y)
}

/// `dλ/dp` for the generalised linear problem, given `dA/dp` and optionally `dB/dp`.
pub fn eigenvalue_derivative(
    lambda: C64,
    x: &[C64],
    y: &[C64],
    b: Option<&Csr<C64>>,
    da: &Csr<C64>,
    db: Option<&Csr<C64>>,
) -> C64 {
    let n = x.len();
    let mut t = vec![C64::ZERO; n];
    da.spmv(x, &mut t);
    if let Some(db) = db {
        let mut u = vec![C64::ZERO; n];
        db.spmv(x, &mut u);
        for (ti, ui) in t.iter_mut().zip(&u) {
            *ti -= lambda * *ui;
        }
    }
    let num = dotc(y, &t);
    let den = match b {
        Some(b) => {
            let mut u = vec![C64::ZERO; n];
            b.spmv(x, &mut u);
            dotc(y, &u)
        }
        None => dotc(y, x),
    };
    num / den
}

/// `dλ/dp = −yᴴ (∂T/∂p) x / (yᴴ T'(λ) x)` for `T(λ;p) = Σ f_j(λ) A_j(p)`; `dt` holds the split form of `∂T/∂p`
/// (its own `f` functions, evaluated at `λ`). `T'(λ)` uses a central difference of the `f_j` of `p`
/// (complex step `h = 1e-6·max(1,|λ|)`), accurate to about 1e-9 relative for smooth `f_j`.
pub fn nonlinear_eigenvalue_derivative(
    p: &NonlinearEigenProblem,
    dt: &NonlinearEigenProblem,
    lambda: C64,
    x: &[C64],
    y: &[C64],
) -> C64 {
    let n = x.len();
    let mut dtx = vec![C64::ZERO; n];
    dt.apply(lambda, x, &mut dtx);
    let h = C64::new(1e-6 * lambda.norm().max(1.0), 0.0);
    let (mut tp, mut tm) = (vec![C64::ZERO; n], vec![C64::ZERO; n]);
    p.apply(lambda + h, x, &mut tp);
    p.apply(lambda - h, x, &mut tm);
    let tpx: Vec<C64> = tp
        .iter()
        .zip(&tm)
        .map(|(a, b)| (*a - *b) / (h * 2.0))
        .collect();
    -dotc(y, &dtx) / dotc(y, &tpx)
}

/// Directional eigenvalue sensitivities across an `m`-fold nearly-degenerate cluster
/// via Seyranian–Lund–Olhoff subspace perturbation (`ADR 0152`).
#[derive(Debug, Clone)]
pub struct DegenerateSensitivity {
    /// Mode indices belonging to the cluster (in the caller's ordering, or `0..m` from slice input).
    pub cluster_indices: Vec<usize>,
    /// Sorted directional splitting derivatives `d(lambda_k)/dp` for `dp > 0` (`k = 0..m`).
    pub directional_derivatives: Vec<C64>,
    /// `m x m` biorthogonalized interaction matrix `H_{ab} = y_a^H (A' - lambda B') x_b`.
    pub interaction_matrix: Vec<Vec<C64>>,
    /// Smooth cluster-average derivative `tr(H) / m`.
    pub clarke_min_norm: C64,
}

/// Identifies all eigenindices within relative tolerance `rel_tol` of `values[target_idx]`,
/// returned in sorted ascending index order (always containing `target_idx`).
pub fn detect_degenerate_cluster(values: &[C64], target_idx: usize, rel_tol: f64) -> Vec<usize> {
    if target_idx >= values.len() {
        return Vec::new();
    }
    let lam0 = values[target_idx];
    let tol = rel_tol.max(0.0) * lam0.norm().max(1.0);
    (0..values.len())
        .filter(|&j| j == target_idx || (values[j] - lam0).norm() <= tol)
        .collect()
}

/// Inverts a tiny `m x m` complex matrix by Gauss-Jordan elimination with partial pivoting.
pub fn invert_small_c64(mat: &[Vec<C64>]) -> Result<Vec<Vec<C64>>, SolverError> {
    let m = mat.len();
    if m == 0 {
        return Ok(Vec::new());
    }
    let mut max_abs = 0.0_f64;
    let mut a = vec![vec![C64::ZERO; m]; m];
    let mut inv = vec![vec![C64::ZERO; m]; m];
    for i in 0..m {
        if mat[i].len() != m {
            return Err(SolverError::InvalidArgument(
                "non-square Gram matrix in biorthogonalize_cluster",
            ));
        }
        inv[i][i] = C64::ONE;
        for j in 0..m {
            let v = mat[i][j];
            if !v.is_finite() {
                return Err(SolverError::InvalidArgument("non-finite Gram matrix entry"));
            }
            max_abs = max_abs.max(v.norm());
            a[i][j] = v;
        }
    }
    let sing_floor = 1e-13 * max_abs.max(1e-300);

    for k in 0..m {
        let mut piv_r = k;
        let mut piv_norm = a[k][k].norm();
        for r in (k + 1)..m {
            let nrm = a[r][k].norm();
            if nrm > piv_norm {
                piv_norm = nrm;
                piv_r = r;
            }
        }
        if piv_norm <= sing_floor {
            return Err(SolverError::Singular);
        }
        if piv_r != k {
            a.swap(k, piv_r);
            inv.swap(k, piv_r);
        }
        let diag_inv = C64::ONE / a[k][k];
        for j in k..m {
            a[k][j] *= diag_inv;
        }
        for j in 0..m {
            inv[k][j] *= diag_inv;
        }
        for r in 0..m {
            if r == k {
                continue;
            }
            let f = a[r][k];
            if f != C64::ZERO {
                for j in k..m {
                    let akj = a[k][j];
                    a[r][j] -= f * akj;
                }
                for j in 0..m {
                    let ikj = inv[k][j];
                    inv[r][j] -= f * ikj;
                }
            }
        }
    }
    Ok(inv)
}

/// Biorthogonalized `(right_vectors, left_vectors)` basis pair returned by [`biorthogonalize_cluster`].
pub type BiorthogonalCluster = (Vec<Vec<C64>>, Vec<Vec<C64>>);

/// Biorthogonalizes an `m`-dimensional modal cluster `(X, Y)` against mass operator `B` so
/// `Y^H B X_new = I_m` (returning `(X_new, Y)`).
pub fn biorthogonalize_cluster(
    x_cols: &[Vec<C64>],
    y_cols: &[Vec<C64>],
    b: Option<&Csr<C64>>,
) -> Result<BiorthogonalCluster, SolverError> {
    let m = x_cols.len();
    if y_cols.len() != m {
        return Err(SolverError::InvalidArgument(
            "x_cols and y_cols must have identical cluster size",
        ));
    }
    if m == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let n = x_cols[0].len();
    for c_idx in 0..m {
        if x_cols[c_idx].len() != n || y_cols[c_idx].len() != n {
            return Err(SolverError::InvalidArgument(
                "vector length mismatch in biorthogonalize_cluster",
            ));
        }
    }

    let bx_cols: Vec<Vec<C64>> = x_cols
        .iter()
        .map(|x| match b {
            Some(mat) => {
                let mut t = vec![C64::ZERO; n];
                mat.spmv(x, &mut t);
                t
            }
            None => x.clone(),
        })
        .collect();

    let mut gram = vec![vec![C64::ZERO; m]; m];
    for a in 0..m {
        for b_idx in 0..m {
            gram[a][b_idx] = dotc(&y_cols[a], &bx_cols[b_idx]);
        }
    }
    let g_inv = invert_small_c64(&gram)?;

    let mut x_new = vec![vec![C64::ZERO; n]; m];
    for j in 0..m {
        for a in 0..m {
            let w = g_inv[a][j];
            for i in 0..n {
                x_new[j][i] += x_cols[a][i] * w;
            }
        }
    }
    Ok((x_new, y_cols.to_vec()))
}

/// Solves the `m x m` Seyranian–Lund–Olhoff interaction eigenproblem `H v = mu I_m v` for a degenerate
/// cluster `(X, Y)` around eigenvalue `lambda`, returning sorted directional splitting slopes for `dp > 0`.
pub fn degenerate_eigenvalue_derivative(
    lambda: C64,
    x_cols: &[Vec<C64>],
    y_cols: &[Vec<C64>],
    b: Option<&Csr<C64>>,
    da: &Csr<C64>,
    db: Option<&Csr<C64>>,
) -> Result<DegenerateSensitivity, SolverError> {
    let m = x_cols.len();
    if m == 0 {
        return Ok(DegenerateSensitivity {
            cluster_indices: Vec::new(),
            directional_derivatives: Vec::new(),
            interaction_matrix: Vec::new(),
            clarke_min_norm: C64::ZERO,
        });
    }
    let (xb, yb) = biorthogonalize_cluster(x_cols, y_cols, b)?;
    let n = xb[0].len();
    let mut h_mat = vec![vec![C64::ZERO; m]; m];
    let mut t = vec![C64::ZERO; n];
    let mut u = vec![C64::ZERO; n];
    for b_idx in 0..m {
        da.spmv(&xb[b_idx], &mut t);
        if let Some(db_mat) = db {
            db_mat.spmv(&xb[b_idx], &mut u);
            for (ti, ui) in t.iter_mut().zip(&u) {
                *ti -= lambda * *ui;
            }
        }
        for a_idx in 0..m {
            h_mat[a_idx][b_idx] = dotc(&yb[a_idx], &t);
        }
    }

    let h_dense = Dense::from_fn(m, m, |i, j| h_mat[i][j]);
    let eye = Dense::<C64>::identity(m);
    let (mut dir, _) = generalized_eig_c64(&h_dense, &eye).map_err(|_| SolverError::Singular)?;
    dir.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| a.im.total_cmp(&b.im)));

    let trace = (0..m)
        .map(|i| h_mat[i][i])
        .fold(C64::ZERO, |acc, v| acc + v);
    let clarke_min_norm = trace.scale(1.0 / (m as f64));
    Ok(DegenerateSensitivity {
        cluster_indices: (0..m).collect(),
        directional_derivatives: dir,
        interaction_matrix: h_mat,
        clarke_min_norm,
    })
}

/// Diagonalizes the summed `m x m` interaction matrix `H_tot = sum_c H_c` (`Y^H B X = I_m`)
/// and projects each cell matrix `H_c` onto the biorthogonal eigenbranch ranked `rank` when
/// sorted ascending by `(Re, Im)`.
///
/// Returns `(dir_dlam, per_cell_dlam)` satisfying `sum_c per_cell_dlam[c] == dir_dlam[rank]`.
pub fn rotated_cluster_cell_derivatives(
    h_cells: &[Vec<Vec<C64>>],
    rank: usize,
) -> Result<(Vec<C64>, Vec<C64>), SolverError> {
    if h_cells.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let m = h_cells[0].len();
    if m == 0 {
        return Ok((Vec::new(), vec![C64::ZERO; h_cells.len()]));
    }
    if m == 1 {
        let tot = h_cells.iter().fold(C64::ZERO, |acc, h| acc + h[0][0]);
        let per = h_cells.iter().map(|h| h[0][0]).collect();
        return Ok((vec![tot], per));
    }

    let mut h_tot = vec![vec![C64::ZERO; m]; m];
    for h in h_cells {
        if h.len() != m {
            return Err(SolverError::InvalidArgument(
                "cluster cell interaction dimension mismatch",
            ));
        }
        for i in 0..m {
            for j in 0..m {
                h_tot[i][j] += h[i][j];
            }
        }
    }

    let h_dense = Dense::from_fn(m, m, |i, j| h_tot[i][j]);
    let eye = Dense::<C64>::identity(m);
    let (eigs, vecs) = generalized_eig_c64(&h_dense, &eye).map_err(|_| SolverError::Singular)?;
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| {
        eigs[a]
            .re
            .total_cmp(&eigs[b].re)
            .then_with(|| eigs[a].im.total_cmp(&eigs[b].im))
            .then_with(|| a.cmp(&b))
    });
    let dir_dlam: Vec<C64> = order.iter().map(|&k| eigs[k]).collect();
    let sel_col = order[rank.min(m - 1)];

    let mut v_mat = vec![vec![C64::ZERO; m]; m];
    for i in 0..m {
        for j in 0..m {
            v_mat[i][j] = vecs[(i, j)];
        }
    }
    let (row_w, col_v) = match invert_small_c64(&v_mat) {
        Ok(v_inv) => (
            v_inv[sel_col].clone(),
            (0..m).map(|b| v_mat[b][sel_col]).collect(),
        ),
        Err(_) => {
            let mut e = vec![C64::ZERO; m];
            e[rank.min(m - 1)] = C64::ONE;
            (e.clone(), e)
        }
    };

    let per_cell: Vec<C64> = h_cells
        .iter()
        .map(|h| {
            let mut acc = C64::ZERO;
            for a in 0..m {
                for b in 0..m {
                    acc += row_w[a] * h[a][b] * col_v[b];
                }
            }
            acc
        })
        .collect();
    Ok((dir_dlam, per_cell))
}

/// Computes the minimum-norm Clarke subgradient vector across `P` parameter interaction matrices `h_mats[p]` (`m x m`),
/// projected onto scalar real objective weight `target_weights` (`g_k(v) = Re(target_weights.conj() * v^H H_k v)`).
pub fn clarke_subgradient_from_interactions(
    h_mats: &[Vec<Vec<C64>>],
    target_weights: C64,
) -> Vec<f64> {
    let p_cnt = h_mats.len();
    if p_cnt == 0 {
        return Vec::new();
    }
    let m = h_mats[0].len();
    if m == 0 {
        return vec![0.0; p_cnt];
    }
    if m == 1 {
        return h_mats
            .iter()
            .map(|h| (target_weights.conj() * h[0][0]).re)
            .collect();
    }
    // Extract the m modal diagonal sensitivity vectors g^{(a)}_p = Re(w^* H_{p, aa}) and find the
    // minimum-l2-norm vector inside their convex hull co{ g^{(0)}, ..., g^{(m-1)} } via pairwise/PGD steps.
    let verts: Vec<Vec<f64>> = (0..m)
        .map(|a| {
            h_mats
                .iter()
                .map(|h| (target_weights.conj() * h[a][a]).re)
                .collect()
        })
        .collect();
    let mut alpha = vec![1.0 / (m as f64); m];
    let eval_g = |alp: &[f64]| -> Vec<f64> {
        let mut g = vec![0.0; p_cnt];
        for (a, &wa) in alp.iter().enumerate() {
            for p in 0..p_cnt {
                g[p] += wa * verts[a][p];
            }
        }
        g
    };
    let mut g_cur = eval_g(&alpha);
    for _ in 0..128 {
        // Away-step Frank-Wolfe vertex selection on the unit simplex
        let mut best_in = 0usize;
        let mut best_dot = f64::INFINITY;
        let mut best_out = 0usize;
        let mut worst_dot = f64::NEG_INFINITY;
        for (a, va) in verts.iter().enumerate() {
            let dot: f64 = g_cur.iter().zip(va).map(|(gi, vi)| gi * vi).sum();
            if dot < best_dot {
                best_dot = dot;
                best_in = a;
            }
            if alpha[a] > 1e-14 && dot > worst_dot {
                worst_dot = dot;
                best_out = a;
            }
        }
        if (worst_dot - best_dot).abs()
            <= 1e-14 * g_cur.iter().map(|v| v * v).sum::<f64>().sqrt().max(1.0)
        {
            break;
        }
        let dir: Vec<f64> = (0..p_cnt)
            .map(|p| verts[best_in][p] - verts[best_out][p])
            .collect();
        let d_n2: f64 = dir.iter().map(|x| x * x).sum();
        if d_n2 <= 1e-30 {
            break;
        }
        let g_dot_d: f64 = g_cur.iter().zip(&dir).map(|(gi, di)| gi * di).sum();
        let step = (-g_dot_d / d_n2).clamp(0.0, alpha[best_out]);
        if step <= 0.0 {
            break;
        }
        alpha[best_in] += step;
        alpha[best_out] -= step;
        g_cur = eval_g(&alpha);
    }
    g_cur
}

/// Result of matching new modes to previous ones.
#[derive(Debug, Clone)]
pub struct ModeMatch {
    /// `assignment[i]` = index of the new mode matched to old mode `i`.
    pub assignment: Vec<usize>,
    /// Overlap (in `[0, 1]`) of every matched pair.
    pub overlap: Vec<f64>,
    /// Matches with overlap below `min_overlap`, or whose runner-up overlap is within `ambiguity`× of the best.
    pub uncertain: Vec<bool>,
}

/// Rectangular Hungarian algorithm (Kuhn–Munkres, `O(n_rows² * n_cols)`) minimising total cost
/// when assigning each of `n_rows` rows to a distinct column (`n_rows <= n_cols`).
/// Returns `assignment[row] = col`.
pub fn hungarian_rectangular(cost: &[Vec<f64>]) -> Vec<usize> {
    let n = cost.len();
    if n == 0 {
        return Vec::new();
    }
    let m = cost[0].len();
    assert!(
        n <= m,
        "hungarian_rectangular requires n_rows ({n}) <= n_cols ({m})"
    );
    for (r, row) in cost.iter().enumerate() {
        assert_eq!(
            row.len(),
            m,
            "hungarian_rectangular cost row {r} has len {}, expected {m}",
            row.len()
        );
    }
    let (mut u, mut v) = (vec![0.0; n + 1], vec![0.0; m + 1]);
    let (mut p, mut way) = (vec![0usize; m + 1], vec![0usize; m + 1]);
    for i in 1..=n {
        p[0] = i;
        let mut j0 = 0;
        let mut minv = vec![f64::INFINITY; m + 1];
        let mut used = vec![false; m + 1];
        loop {
            used[j0] = true;
            let (i0, mut delta, mut j1) = (p[j0], f64::INFINITY, 0);
            for j in 1..=m {
                if !used[j] {
                    let cur = cost[i0 - 1][j - 1] - u[i0] - v[j];
                    if cur < minv[j] {
                        minv[j] = cur;
                        way[j] = j0;
                    }
                    if minv[j] < delta {
                        delta = minv[j];
                        j1 = j;
                    }
                }
            }
            for j in 0..=m {
                if used[j] {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }
            j0 = j1;
            if p[j0] == 0 {
                break;
            }
        }
        loop {
            let j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
            if j0 == 0 {
                break;
            }
        }
    }
    let mut assignment = vec![0usize; n];
    for j in 1..=m {
        if p[j] != 0 {
            assignment[p[j] - 1] = j - 1;
        }
    }
    assignment
}

/// Hungarian algorithm (Kuhn–Munkres, `O(n³)`) minimising the total cost of a square assignment.
fn hungarian(cost: &[Vec<f64>]) -> Vec<usize> {
    hungarian_rectangular(cost)
}

/// Matches `new` modes (columns of length `n`) to `old` modes by `B`-overlap (`b = None`: Euclidean).
/// `old` and `new` need the same number of modes.
pub fn match_modes(
    old: &[Vec<C64>],
    new: &[Vec<C64>],
    b: Option<&Csr<C64>>,
    min_overlap: f64,
    ambiguity: f64,
) -> ModeMatch {
    let m = old.len();
    assert_eq!(
        new.len(),
        m,
        "old and new must hold the same number of modes"
    );
    let weigh = |x: &[C64]| -> Vec<C64> {
        match b {
            Some(b) => {
                let mut t = vec![C64::ZERO; x.len()];
                b.spmv(x, &mut t);
                t
            }
            None => x.to_vec(),
        }
    };
    let bnew: Vec<Vec<C64>> = new.iter().map(|x| weigh(x)).collect();
    let nrm_new: Vec<f64> = new
        .iter()
        .zip(&bnew)
        .map(|(x, bx)| dotc(x, bx).re.max(0.0))
        .collect();
    let nrm_old: Vec<f64> = old.iter().map(|x| dotc(x, &weigh(x)).re.max(0.0)).collect();
    let mut overlap = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let d = dotc(&old[i], &bnew[j]);
            overlap[i][j] = d.norm_sqr() / (nrm_old[i] * nrm_new[j]).max(1e-300);
        }
    }
    let cost: Vec<Vec<f64>> = overlap
        .iter()
        .map(|r| r.iter().map(|o| 1.0 - o).collect())
        .collect();
    let assignment = if m == 0 { Vec::new() } else { hungarian(&cost) };
    let mut ov = Vec::with_capacity(m);
    let mut uncertain = Vec::with_capacity(m);
    for i in 0..m {
        let best = overlap[i][assignment[i]];
        let runner = (0..m)
            .filter(|&j| j != assignment[i])
            .map(|j| overlap[i][j])
            .fold(0.0, f64::max);
        ov.push(best);
        uncertain.push(best < min_overlap || runner * ambiguity > best);
    }
    ModeMatch {
        assignment,
        overlap: ov,
        uncertain,
    }
}

/// Follows modes along a parameter sweep. Feed the modes (values and vectors) at each parameter step to
/// [`Tracker::step`]; the returned order is stable: entry `i` is always the same physical mode.
pub struct Tracker {
    prev: Vec<Vec<C64>>,
    pub min_overlap: f64,
    pub ambiguity: f64,
    /// Steps on which at least one match was flagged uncertain.
    pub uncertain_steps: Vec<usize>,
    steps: usize,
}

impl Tracker {
    pub fn new(initial: Vec<Vec<C64>>) -> Self {
        Self {
            prev: initial,
            min_overlap: 0.5,
            ambiguity: 2.0,
            uncertain_steps: Vec::new(),
            steps: 0,
        }
    }

    /// Reorders `values`/`vectors` of the new step to follow the tracked modes; returns the match.
    pub fn step(
        &mut self,
        values: &mut [C64],
        vectors: &mut [Vec<C64>],
        b: Option<&Csr<C64>>,
    ) -> ModeMatch {
        self.steps += 1;
        let mm = match_modes(&self.prev, vectors, b, self.min_overlap, self.ambiguity);
        let (v0, x0) = (values.to_vec(), vectors.to_vec());
        for (i, &j) in mm.assignment.iter().enumerate() {
            values[i] = v0[j];
            vectors[i] = x0[j].clone();
        }
        if mm.uncertain.iter().any(|&u| u) {
            self.uncertain_steps.push(self.steps);
        }
        self.prev = vectors.to_vec();
        mm
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hungarian_rectangular_empty_and_square() {
        assert!(hungarian_rectangular(&[]).is_empty());
        let cost = vec![
            vec![0.9, 0.1, 0.8],
            vec![0.8, 0.9, 0.05],
            vec![0.02, 0.7, 0.9],
        ];
        assert_eq!(hungarian_rectangular(&cost), vec![1, 2, 0]);
        assert_eq!(hungarian(&cost), vec![1, 2, 0]);
    }

    #[test]
    fn hungarian_rectangular_wide_matrix_picks_global_optimum() {
        // Row 0 prefers col 2 strongly unless greedy takes col 1 first.
        // 3 targets across 8 eigenstates, mimicking avoided-crossing mode tracking.
        let mut cost = vec![vec![0.99; 8]; 3];
        cost[0][2] = 0.05;
        cost[0][5] = 0.06;
        cost[1][5] = 0.01;
        cost[1][2] = 0.20;
        cost[2][7] = 0.03;
        // Greedy from row 0 might work here, so test a true trap where row 0's 1st choice steals row 1's only good match:
        let trap = vec![
            vec![0.9, 0.10, 0.12, 0.9, 0.9, 0.9, 0.9, 0.9],
            vec![0.9, 0.01, 0.85, 0.9, 0.9, 0.9, 0.9, 0.9],
            vec![0.9, 0.90, 0.90, 0.9, 0.9, 0.02, 0.9, 0.9],
        ];
        // Optimal: row 0 -> col 2 (0.12), row 1 -> col 1 (0.01), row 2 -> col 5 (0.02) => total 0.15 < greedy (0.10+0.85+0.02=0.97)
        assert_eq!(hungarian_rectangular(&trap), vec![2, 1, 5]);
        assert_eq!(hungarian_rectangular(&cost), vec![2, 5, 7]);
    }

    #[test]
    fn degenerate_subspace_splitting_matches_exact_hermitian_and_complex_symmetric() {
        let diag_csr = |d0: C64, d1: C64, d2: C64| -> Csr<C64> {
            Csr::from_triplets(3, 3, &[(0, 0, d0), (1, 1, d1), (2, 2, d2)]).unwrap()
        };
        // 1. Hermitian 2-fold doublet lambda = 2.0 on x_0, x_1 with symmetry-breaking coupling H = [[1, 2-i], [2+i, -1]]
        // Eigenvalues of H are +- sqrt(1 + 5) = +- sqrt(6) -> exact directional derivatives!
        let b = diag_csr(C64::ONE, C64::ONE, C64::ONE);
        let x0 = vec![C64::new(0.6, 0.0), C64::new(0.8, 0.0), C64::ZERO];
        let x1 = vec![C64::new(-0.8, 0.0), C64::new(0.6, 0.0), C64::ZERO];
        let da = Csr::from_triplets(
            3,
            3,
            &[
                (0, 0, C64::new(1.0, 0.0)),
                (0, 1, C64::new(2.0, -1.0)),
                (1, 0, C64::new(2.0, 1.0)),
                (1, 1, C64::new(-1.0, 0.0)),
            ],
        )
        .unwrap();
        let res = degenerate_eigenvalue_derivative(
            C64::new(2.0, 0.0),
            &[x0.clone(), x1.clone()],
            &[x0, x1],
            Some(&b),
            &da,
            None,
        )
        .unwrap();
        let expected = 6.0_f64.sqrt();
        assert!((res.directional_derivatives[0] - C64::new(-expected, 0.0)).norm() < 1e-11);
        assert!((res.directional_derivatives[1] - C64::new(expected, 0.0)).norm() < 1e-11);
        assert!(res.clarke_min_norm.norm() < 1e-12);

        // Compare against tiny exact perturbation A(p) = diag(2, 2, 5) + p * da
        let p = 1e-6;
        let a_p = Dense::from_fn(2, 2, |i, j| {
            let base = if i == j {
                C64::new(2.0, 0.0)
            } else {
                C64::ZERO
            };
            let c = match (i, j) {
                (0, 0) => C64::new(1.0, 0.0),
                (0, 1) => C64::new(2.0, -1.0),
                (1, 0) => C64::new(2.0, 1.0),
                _ => C64::new(-1.0, 0.0),
            };
            base + c.scale(p)
        });
        let (mut lams_p, _) = generalized_eig_c64(&a_p, &Dense::identity(2)).unwrap();
        lams_p.sort_by(|a, b| a.re.total_cmp(&b.re));
        for k in 0..2 {
            let slope_fd = (lams_p[k] - C64::new(2.0, 0.0)).scale(1.0 / p);
            assert!((res.directional_derivatives[k] - slope_fd).norm() < 1e-9);
        }

        // 2. Non-Hermitian complex-symmetric doublet (`y = x.conj()`, `B` complex diagonal)
        let b_cx = diag_csr(C64::new(2.0, 0.4), C64::new(2.0, 0.4), C64::new(1.0, 0.0));
        let cx0 = [C64::new(1.0, 0.2), C64::new(0.0, 0.0), C64::ZERO];
        let cx1 = [C64::new(0.0, 0.0), C64::new(1.0, 0.2), C64::ZERO];
        // Mix them intentionally in input basis so biorthogonalize_cluster must decouple Non-unit Gram matrix!
        let m0 = vec![cx0[0] + cx1[1] * 0.3, cx1[1] * 0.3, C64::ZERO];
        let m1 = vec![cx0[0] * (-0.5), cx1[1] * 1.2, C64::ZERO];
        let y0: Vec<C64> = m0.iter().map(|z| z.conj()).collect();
        let y1: Vec<C64> = m1.iter().map(|z| z.conj()).collect();
        let da_cx = Csr::from_triplets(
            3,
            3,
            &[
                (0, 0, C64::new(0.5, -0.3)),
                (0, 1, C64::new(1.2, 0.4)),
                (1, 0, C64::new(1.2, 0.4)),
                (1, 1, C64::new(-0.5, 0.7)),
            ],
        )
        .unwrap();
        let res_cx = degenerate_eigenvalue_derivative(
            C64::new(3.0, -0.2),
            &[m0, m1],
            &[y0, y1],
            Some(&b_cx),
            &da_cx,
            None,
        )
        .unwrap();
        // Exact 2x2 eigenvalues of B_2^-1 (da_cx_2)
        let inv_b = C64::ONE / C64::new(2.0, 0.4);
        let a_cx = Dense::from_fn(2, 2, |i, j| {
            let base = if i == j {
                C64::new(3.0, -0.2) * C64::new(2.0, 0.4)
            } else {
                C64::ZERO
            };
            let d = match (i, j) {
                (0, 0) => C64::new(0.5, -0.3),
                (1, 1) => C64::new(-0.5, 0.7),
                _ => C64::new(1.2, 0.4),
            };
            let _ = inv_b;
            base + d.scale(p)
        });
        let b2 = Dense::from_fn(2, 2, |i, j| {
            if i == j {
                C64::new(2.0, 0.4)
            } else {
                C64::ZERO
            }
        });
        let (mut lams_cx, _) = generalized_eig_c64(&a_cx, &b2).unwrap();
        lams_cx.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| a.im.total_cmp(&b.im)));
        let mut exact_cx: Vec<C64> = lams_cx
            .iter()
            .map(|&l| (l - C64::new(3.0, -0.2)).scale(1.0 / p))
            .collect();
        exact_cx.sort_by(|a, b| a.re.total_cmp(&b.re).then_with(|| a.im.total_cmp(&b.im)));
        for k in 0..2 {
            assert!((res_cx.directional_derivatives[k] - exact_cx[k]).norm() < 1e-9);
        }

        // 3. detect_degenerate_cluster + clarke_subgradient_from_interactions
        let vals = [
            C64::new(1.0, 0.0),
            C64::new(2.0, 0.0),
            C64::new(2.0 + 1e-7, 0.0),
            C64::new(4.0, 0.0),
        ];
        assert_eq!(detect_degenerate_cluster(&vals, 1, 1e-5), vec![1, 2]);
        let h_opp = vec![vec![
            vec![C64::new(3.0, 0.0), C64::ZERO],
            vec![C64::ZERO, C64::new(-3.0, 0.0)],
        ]];
        let g = clarke_subgradient_from_interactions(&h_opp, C64::ONE);
        assert!(g[0].abs() < 1e-12);
    }
}
