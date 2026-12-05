//! Real block Arnoldi with shift-and-invert for the real, non-symmetric pencil of the 2D waveguide modes (`ems`): the eigenvalues of
//! `A x = lambda B x` nearest a real shift, real vectors, complex Ritz values skipped. The library's Krylov-Schur solves a real
//! non-symmetric pencil only in complex arithmetic, where the real eigenvalues of this non-normal pencil pick up imaginary parts of
//! 1e-8 to 1e-5 relative (finding of phase 3); here the arithmetic stays real, so real eigenvalues stay real. Ported unchanged from
//! the old `eigen.rs` onto the one matrix type and `driver::DirectSolver`.

use crate::linalg::csr::RCsr as Csr;
use crate::linalg::driver::DirectSolver;
use crate::linalg::faer_glue::{clear_upper_vector_state, dense_par_dim};
use crate::linalg::par;

/// Fixed chunk length for thread-invariant reductions and vector updates (`ADR 11`).
const CHUNK: usize = 4096;

/// Sequential fixed-chunk dot product matching the chunk reduction order of [`dot`].
#[inline]
fn dot_chunked_serial(a: &[f64], b: &[f64]) -> f64 {
    debug_assert_eq!(a.len(), b.len());
    let mut total = 0.0f64;
    for (ac, bc) in a.chunks(CHUNK).zip(b.chunks(CHUNK)) {
        let mut s = 0.0f64;
        for (&x, &y) in ac.iter().zip(bc) {
            s += x * y;
        }
        total += s;
    }
    total
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let nch = a.len().div_ceil(CHUNK);
    let parts = par::chunk_map(nch, worth_par(a.len()), |c| {
        let s = c * CHUNK;
        let e = (s + CHUNK).min(a.len());
        let mut acc = 0.0f64;
        for (&x, &y) in a[s..e].iter().zip(&b[s..e]) {
            acc += x * y;
        }
        acc
    });
    parts.into_iter().sum()
}

#[derive(Clone, Debug)]
pub struct EigOpts {
    /// relative residual `|OP x - nu x| / |nu x|` required of every returned pair
    pub tol: f64,
    /// cap on the Krylov basis size (memory is about 3 n dim doubles)
    pub max_dim: usize,
    /// block size; 0 picks `min(nev, 8)`
    pub block: usize,
}

impl Default for EigOpts {
    fn default() -> Self {
        EigOpts {
            tol: 1e-10,
            max_dim: 0,
            block: 0,
        }
    }
}

#[derive(Clone, Debug)]
pub struct EigPairs {
    /// eigenvalues of the original problem, closest to the shift first
    pub values: Vec<f64>,
    /// matching eigenvectors (unit norm: M-norm for the symmetric solver, 2-norm otherwise)
    pub vectors: Vec<Vec<f64>>,
    /// relative residuals `||A x - lambda B x||_2 / (||A x||_2 + |lambda| ||B x||_2 + 1e-30)`
    pub residuals: Vec<f64>,
    /// size of the Krylov basis that was used
    pub dim: usize,
    /// Krylov restarts / cycles executed
    pub restarts: usize,
    /// operator matvec / shifted-solve applications executed
    pub matvecs: usize,
    /// whether every requested pair met the tolerance
    pub converged: bool,
    /// a *converged complex pair* (conjugate Ritz values: a leaky or complex-propagation-constant mode) is among the wanted eigenvalues.
    /// The real solver then stops and returns what it has; the caller must solve the pencil in complex arithmetic. Never set by the
    /// symmetric solvers.
    pub complex_found: bool,
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    }
}

fn max_dim_for(n: usize, nev: usize, opts: &EigOpts) -> usize {
    let cap = if opts.max_dim > 0 {
        opts.max_dim
    } else if n > 40_000 {
        (40_000_000 / n.max(1)).clamp(4 * nev + 24, 160)
    } else {
        (60_000_000 / n.max(1)).clamp(4 * nev + 24, 600)
    };
    cap.min(n)
}

fn worth_par(work: usize) -> bool {
    // a task on the shared pool costs about 10 microseconds, a few thousand multiply-adds
    work >= 100_000 && crate::par::threads() > 1
}

/// `<q_k, w>` for every vector `q_k`, with thread-invariant fixed-chunk dot reductions (`ADR 11`).
fn par_dots(vs: &[Vec<f64>], w: &[f64]) -> Vec<f64> {
    let m = vs.len();
    if m == 0 {
        return Vec::new();
    }
    if m == 1 {
        return vec![dot(&vs[0], w)];
    }
    par::chunk_map(m, worth_par(m * w.len()), |k| dot_chunked_serial(&vs[k], w))
}

/// `sum_k y_k q_k` with rows split in thread-invariant fixed [`CHUNK`] blocks (`ADR 11`).
fn par_combine(vs: &[Vec<f64>], y: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n];
    par::for_chunks_mut(&mut out, CHUNK, worth_par(vs.len() * n), |ci, o| {
        let r0 = ci * CHUNK;
        let len = o.len();
        for (q, &yk) in vs.iter().zip(y) {
            if yk != 0.0 {
                for (x, a) in o.iter_mut().zip(&q[r0..r0 + len]) {
                    *x += yk * a;
                }
            }
        }
    });
    out
}

/// `w -= sum_k c_k q_k`, rows split in thread-invariant fixed [`CHUNK`] blocks (`ADR 11`).
fn par_subtract(w: &mut [f64], vs: &[Vec<f64>], coef: &[f64]) {
    par::for_chunks_mut(w, CHUNK, worth_par(vs.len() * w.len()), |ci, o| {
        let r0 = ci * CHUNK;
        let len = o.len();
        for (q, &ck) in vs.iter().zip(coef) {
            if ck != 0.0 {
                for (x, a) in o.iter_mut().zip(&q[r0..r0 + len]) {
                    *x -= ck * a;
                }
            }
        }
    });
}

/// General real pencil `A x = lambda B x` with real eigenvalues wanted (A - sigma B must be
/// nonsingular), nearest to the real shift `sigma`. Eigenpairs whose Ritz value is complex are
/// skipped. Used for the (indefinite) mode-analysis pencil.
pub fn eigs_general(
    a: &Csr,
    b: &Csr,
    sigma: f64,
    nev: usize,
    opts: &EigOpts,
) -> Result<EigPairs, String> {
    let n = a.nrows();
    if nev == 0 || nev >= n {
        return Err("number of eigenvalues must be between 1 and n-1".into());
    }
    let shifted = a.add_scaled(b, -sigma);
    let mut solver = DirectSolver::new(&shifted, false)?;
    solver.set_shift_invert_pencil(true);
    let p = if opts.block > 0 {
        opts.block
    } else {
        nev.min(8)
    };
    // a warm start (P5b): the previous solve's modes are the first block, all of them
    let ticket = crate::warm::begin("arnoldi_real", n, nev);
    let warm_cols: Option<Vec<f64>> = ticket.as_ref().and_then(|t| t.start_columns::<f64>());
    let p = if warm_cols.is_some() { p.max(nev) } else { p };
    let max_dim = max_dim_for(n, nev, opts);

    let mut v: Vec<Vec<f64>> = Vec::new();
    let mut ov: Vec<Vec<f64>> = Vec::new();
    let mut h: Vec<Vec<f64>> = Vec::new(); // h[i][j] = v_i . (OP v_j)
    let mut rng = Rng(0xD1B54A32D192ED03);
    let mut cand: Vec<Vec<f64>> = (0..p)
        .map(|_| (0..n).map(|_| rng.next()).collect())
        .collect();
    if let Some(w) = &warm_cols {
        for (c, prev) in cand.iter_mut().zip(w.chunks(n)) {
            c.copy_from_slice(prev);
        }
    }
    let a_fro = a.frobenius();
    let b_fro = b.frobenius();
    let finish_residuals = |out: &mut EigPairs| {
        out.residuals.clear();
        out.residuals.reserve(out.values.len());
        let mut ax = vec![0.0; n];
        let mut bx = vec![0.0; n];
        for (&lam, vec) in out.values.iter().zip(&out.vectors) {
            a.spmv(vec, &mut ax);
            b.spmv(vec, &mut bx);
            let ax_n = dot(&ax, &ax).sqrt();
            let bx_n = dot(&bx, &bx).sqrt();
            let x_n = dot(vec, vec).sqrt();
            let r2: f64 = ax
                .iter()
                .zip(&bx)
                .map(|(&ai, &bi)| (ai - lam * bi).powi(2))
                .sum();
            let vec_denom = ax_n + lam.abs() * bx_n;
            let rg_scale = (a_fro + lam.abs() * b_fro) * x_n;
            let denom = if vec_denom < 1e-10 * rg_scale {
                rg_scale + 1e-30
            } else {
                vec_denom + 1e-30
            };
            out.residuals.push(r2.sqrt() / denom);
        }
    };
    let mut cycles = 0usize;
    let mut matvecs = 0usize;
    let mut restarts = 0usize;
    let max_restarts = if n > 40_000 { 24 } else { 8 };
    loop {
        cycles += 1;
        crate::progress::check()?;
        let before = v.len();
        for mut w in cand.drain(..) {
            let w0 = dot(&w, &w).sqrt();
            for _pass in 0..2 {
                let coef = par_dots(&v, &w);
                par_subtract(&mut w, &v, &coef);
            }
            let nrm = dot(&w, &w).sqrt();
            if nrm > 1e-10 * w0 && nrm > 0.0 && v.len() < max_dim {
                w.iter_mut().for_each(|x| *x /= nrm);
                v.push(w);
            }
        }
        let mut e = v.len();
        if e == before && e < max_dim {
            // Warm-start or invariant subspace exhausted before convergence: replenish with deterministic random directions
            for _ in 0..p.max(2) {
                if v.len() >= max_dim {
                    break;
                }
                let mut w: Vec<f64> = (0..n).map(|_| rng.next()).collect();
                let w0 = dot(&w, &w).sqrt();
                for _pass in 0..2 {
                    let coef = par_dots(&v, &w);
                    par_subtract(&mut w, &v, &coef);
                }
                let nrm = dot(&w, &w).sqrt();
                if nrm > 1e-10 * w0 && nrm > 0.0 {
                    w.iter_mut().for_each(|x| *x /= nrm);
                    v.push(w);
                }
            }
            e = v.len();
        }
        if e == before {
            break;
        }
        let rhs: Vec<Vec<f64>> = (before..e).map(|j| b.matvec(&v[j])).collect();
        matvecs += rhs.len();
        ov.extend(solver.try_solve_many(&rhs)?);
        for row in h.iter_mut() {
            row.resize(e, 0.0);
        }
        h.resize(e, vec![0.0; e]);
        for j in before..e {
            let col = par_dots(&v[..e], &ov[j]);
            for i in 0..e {
                h[i][j] = col[i];
            }
        }
        for i in before..e {
            let row = par_dots(&ov[..before], &v[i]);
            h[i][..before].copy_from_slice(&row[..before]);
        }
        let flat: Vec<f64> = (0..e)
            .flat_map(|i| (0..e).map(move |j| (i, j)))
            .map(|(i, j)| h[i][j])
            .collect();
        let ritz = eig_general(&flat, e)?;
        let mut idx: Vec<usize> = (0..e).collect();
        idx.sort_by(|&a, &b| {
            let (za, zb) = (&ritz[a].value, &ritz[b].value);
            (zb.0.hypot(zb.1)).partial_cmp(&za.0.hypot(za.1)).unwrap()
        });
        let mut out = EigPairs {
            values: vec![],
            vectors: vec![],
            residuals: vec![],
            dim: e,
            restarts: cycles,
            matvecs,
            converged: false,
            complex_found: false,
        };
        let mut all_ok = true;
        for (considered, &k) in idx.iter().enumerate() {
            if out.values.len() >= nev || considered >= 3 * nev + 6 {
                break;
            }
            let (re, im) = ritz[k].value;
            // Real or complex: the Ritz values of a real matrix come from its real Schur form, so a real value has an imaginary part of
            // exactly zero and a complex one comes in a conjugate pair; the cutoff only guards against a pair of nearly equal real values
            // that the projection merged, whose imaginary part is below the accuracy `tol` asks of the value itself.
            if im.abs() > 10.0 * opts.tol * re.hypot(im) {
                if considered < nev + 2 {
                    // a genuine complex pair is a wanted mode only if it has converged; an unconverged one is a Ritz artefact, skipped
                    let (yr, yi): (Vec<f64>, Vec<f64>) =
                        ritz[k].vector.iter().map(|z| (z.0, z.1)).unzip();
                    let (xr, xi) = (par_combine(&v[..e], &yr, n), par_combine(&v[..e], &yi, n));
                    let (our, oui) = (par_combine(&ov[..e], &yr, n), par_combine(&ov[..e], &yi, n));
                    let (mut rr, mut ri) = (0.0, 0.0);
                    for t in 0..n {
                        let a = our[t] - (re * xr[t] - im * xi[t]);
                        let b = oui[t] - (re * xi[t] + im * xr[t]);
                        rr += a * a;
                        ri += b * b;
                    }
                    let xn = (dot(&xr, &xr) + dot(&xi, &xi)).sqrt();
                    if (rr + ri).sqrt() / (re.hypot(im) * xn).max(1e-300) <= opts.tol {
                        out.complex_found = true;
                        out.converged = false;
                        finish_residuals(&mut out);
                        return Ok(out);
                    }
                }
                continue;
            }
            // rotate the eigenvector to be real
            let big = ritz[k]
                .vector
                .iter()
                .cloned()
                .fold((0.0f64, 0.0f64), |m, z| {
                    if z.0.hypot(z.1) > m.0.hypot(m.1) {
                        z
                    } else {
                        m
                    }
                });
            let mag = big.0.hypot(big.1);
            let (cr, ci) = (big.0 / mag, -big.1 / mag);
            let y: Vec<f64> = ritz[k].vector.iter().map(|z| z.0 * cr - z.1 * ci).collect();
            let mut x = par_combine(&v[..e], &y, n);
            let mut r = par_combine(&ov[..e], &y, n);
            for t in 0..n {
                r[t] -= re * x[t];
            }
            let xn = dot(&x, &x).sqrt();
            let rel = dot(&r, &r).sqrt() / (re.abs() * xn).max(1e-300);
            if rel > opts.tol {
                all_ok = false;
            }
            x.iter_mut().for_each(|t| *t /= xn);
            out.values.push(sigma + 1.0 / re);
            out.vectors.push(x);
        }
        all_ok &= out.values.len() == nev;
        if all_ok {
            out.converged = true;
            finish_residuals(&mut out);
            if let Some(t) = ticket {
                t.finish(out.vectors.iter().map(Vec::as_slice), cycles);
            }
            return Ok(out);
        }
        if e + p > max_dim {
            if restarts >= max_restarts || e <= 2 * p {
                out.converged = false;
                finish_residuals(&mut out);
                return Ok(out);
            }
            restarts += 1;
            // Explicit thick-Ritz restart: orthonormalize leading real Ritz coefficient vectors in `R^e`,
            // linearly combine `(V, OV)` with zero extra triangular solves, and advance from residuals.
            let keep_target = (2 * nev).max(nev + p).min(e.saturating_sub(p)).max(nev);
            let mut coef_cols: Vec<Vec<f64>> = Vec::with_capacity(keep_target);
            for &k in &idx {
                if coef_cols.len() >= keep_target {
                    break;
                }
                let (_, im) = ritz[k].value;
                if im.abs() > 10.0 * opts.tol * ritz[k].value.0.hypot(im) {
                    // Preserve real/imag subspace of wanted complex pair without splitting.
                    let (yr, yi): (Vec<f64>, Vec<f64>) =
                        ritz[k].vector.iter().map(|z| (z.0, z.1)).unzip();
                    coef_cols.push(yr);
                    if coef_cols.len() < keep_target {
                        coef_cols.push(yi);
                    }
                    continue;
                }
                let big = ritz[k]
                    .vector
                    .iter()
                    .copied()
                    .fold((0.0f64, 0.0f64), |m, z| {
                        if z.0.hypot(z.1) > m.0.hypot(m.1) {
                            z
                        } else {
                            m
                        }
                    });
                let mag = big.0.hypot(big.1).max(1e-300);
                let (cr, ci) = (big.0 / mag, -big.1 / mag);
                coef_cols.push(ritz[k].vector.iter().map(|z| z.0 * cr - z.1 * ci).collect());
            }
            let mut q_cols: Vec<Vec<f64>> = Vec::with_capacity(coef_cols.len());
            for mut col in coef_cols {
                let norm0: f64 = col.iter().map(|x| x * x).sum::<f64>().sqrt();
                if norm0 <= 1e-300 {
                    continue;
                }
                for _ in 0..2 {
                    for q in &q_cols {
                        let d: f64 = q.iter().zip(&col).map(|(a, b)| a * b).sum();
                        for (c_i, &q_i) in col.iter_mut().zip(q) {
                            *c_i -= d * q_i;
                        }
                    }
                }
                let nrm: f64 = col.iter().map(|x| x * x).sum::<f64>().sqrt();
                if nrm > 1e-10 * norm0 && nrm > 0.0 {
                    col.iter_mut().for_each(|x| *x /= nrm);
                    q_cols.push(col);
                }
            }
            if q_cols.is_empty() {
                out.converged = false;
                finish_residuals(&mut out);
                return Ok(out);
            }
            let v_new: Vec<Vec<f64>> = q_cols.iter().map(|q| par_combine(&v[..e], q, n)).collect();
            let ov_new: Vec<Vec<f64>> =
                q_cols.iter().map(|q| par_combine(&ov[..e], q, n)).collect();
            let k_kept = v_new.len();
            let mut h_new = vec![vec![0.0; k_kept]; k_kept];
            for j in 0..k_kept {
                let col = par_dots(&v_new, &ov_new[j]);
                for i in 0..k_kept {
                    h_new[i][j] = col[i];
                }
            }
            let mut next_cand: Vec<Vec<f64>> = Vec::with_capacity(p);
            for c_idx in 0..k_kept {
                if next_cand.len() >= p {
                    break;
                }
                let mut r_vec = ov_new[c_idx].clone();
                let coef_r: Vec<f64> = (0..k_kept).map(|i| h_new[i][c_idx]).collect();
                par_subtract(&mut r_vec, &v_new, &coef_r);
                let rn = dot(&r_vec, &r_vec).sqrt();
                if rn > opts.tol {
                    next_cand.push(r_vec);
                }
            }
            if next_cand.is_empty() {
                next_cand.push(ov_new[k_kept - 1].clone());
            }
            v = v_new;
            ov = ov_new;
            h = h_new;
            cand = next_cand;
            continue;
        }
        cand = (before..e).map(|j| ov[j].clone()).collect();
        if cand.is_empty() {
            break;
        }
    }
    Err("the Krylov space was exhausted before enough eigenpairs were found".into())
}

/// One eigenpair of a general real matrix.
struct GeneralEig {
    value: (f64, f64),
    vector: Vec<(f64, f64)>,
}

/// Eigenpairs of a general real matrix (row-major), for the projected matrix of the Arnoldi process.
/// Keeps small dense eigensolves (`n <= 512`) strictly `Par::Seq` for thread-count determinism (`ADR 11`).
fn eig_general(a: &[f64], n: usize) -> Result<Vec<GeneralEig>, String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::evd::{evd_real, evd_scratch, ComputeEigenvectors};

    let m = faer::Mat::from_fn(n, n, |i, j| a[i * n + j]);
    let par = dense_par_dim(n);
    let mut u_real = faer::Mat::<f64>::zeros(n, n);
    let mut s_re = faer::diag::Diag::<f64>::zeros(n);
    let mut s_im = faer::diag::Diag::<f64>::zeros(n);
    let mut mem = MemBuffer::new(evd_scratch::<f64>(
        n,
        ComputeEigenvectors::No,
        ComputeEigenvectors::Yes,
        par,
        Default::default(),
    ));
    let res = evd_real(
        m.as_ref(),
        s_re.as_mut(),
        s_im.as_mut(),
        None,
        Some(u_real.as_mut()),
        par,
        MemStack::new(&mut mem),
        Default::default(),
    );
    clear_upper_vector_state();
    res.map_err(|e| format!("eigendecomposition failed: {e:?}"))?;

    let mut out = Vec::with_capacity(n);
    let mut j = 0usize;
    while j < n {
        let im = s_im[j];
        if im == 0.0 {
            out.push(GeneralEig {
                value: (s_re[j], 0.0),
                vector: (0..n).map(|i| (u_real[(i, j)], 0.0)).collect(),
            });
            j += 1;
        } else {
            let re = s_re[j];
            out.push(GeneralEig {
                value: (re, im),
                vector: (0..n)
                    .map(|i| (u_real[(i, j)], u_real[(i, j + 1)]))
                    .collect(),
            });
            out.push(GeneralEig {
                value: (re, -im),
                vector: (0..n)
                    .map(|i| (u_real[(i, j)], -u_real[(i, j + 1)]))
                    .collect(),
            });
            j += 2;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn in_pool<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> R {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(f)
    }

    #[test]
    fn fixed_chunk_vector_ops_are_bit_identical_across_thread_counts() {
        let n = 100_003;
        let m = 12;
        let mut rng = Rng(0x1234_5678_9ABC_DEF0);
        let vs: Vec<Vec<f64>> = (0..m)
            .map(|_| (0..n).map(|_| rng.next()).collect())
            .collect();
        let w: Vec<f64> = (0..n).map(|_| rng.next()).collect();
        let coef: Vec<f64> = (0..m).map(|_| rng.next()).collect();

        let (d1, c1, s1) = in_pool(1, || {
            let d = par_dots(&vs, &w);
            let c = par_combine(&vs, &coef, n);
            let mut ws = w.clone();
            par_subtract(&mut ws, &vs, &coef);
            (d, c, ws)
        });
        let (d8, c8, s8) = in_pool(8, || {
            let d = par_dots(&vs, &w);
            let c = par_combine(&vs, &coef, n);
            let mut ws = w.clone();
            par_subtract(&mut ws, &vs, &coef);
            (d, c, ws)
        });
        assert_eq!(d1.len(), d8.len());
        for (a, b) in d1.iter().zip(&d8) {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "par_dots differs between 1 and 8 threads"
            );
        }
        for (a, b) in c1.iter().zip(&c8) {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "par_combine differs between 1 and 8 threads"
            );
        }
        for (a, b) in s1.iter().zip(&s8) {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "par_subtract differs between 1 and 8 threads"
            );
        }
    }

    #[test]
    fn eigs_general_restarts_cleanly_under_tight_max_dim() {
        let n = 80usize;
        let mut trips = Vec::new();
        for i in 0..n {
            trips.push((i, i, 2.0 + (i as f64) * 0.25));
            if i + 1 < n {
                trips.push((i, i + 1, -0.7));
                trips.push((i + 1, i, -0.45));
            }
        }
        let a = Csr::from_triplets(n, n, &trips).unwrap();
        let b = Csr::from_triplets(n, n, &(0..n).map(|i| (i, i, 1.0)).collect::<Vec<_>>()).unwrap();
        let opts = EigOpts {
            tol: 1e-9,
            max_dim: 24,
            block: 2,
        };
        let p1 = in_pool(1, || {
            eigs_general(&a, &b, 1.5, 4, &opts).expect("serial restarted arnoldi")
        });
        let p4 = in_pool(4, || {
            eigs_general(&a, &b, 1.5, 4, &opts).expect("4-thread restarted arnoldi")
        });
        assert!(p1.converged);
        assert_eq!(p1.values.len(), 4);
        assert!(p1.residuals.iter().all(|&r| r < 1e-7));
        assert_eq!(
            p1.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            p4.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            "restarted arnoldi_real must remain bit-identical across thread counts"
        );
    }
}
