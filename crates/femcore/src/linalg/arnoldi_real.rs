//! Real block Arnoldi with shift-and-invert for the real, non-symmetric pencil of the 2D waveguide modes (`ems`): the eigenvalues of
//! `A x = lambda B x` nearest a real shift, real vectors, complex Ritz values skipped. The library's Krylov-Schur solves a real
//! non-symmetric pencil only in complex arithmetic, where the real eigenvalues of this non-normal pencil pick up imaginary parts of
//! 1e-8 to 1e-5 relative (finding of phase 3); here the arithmetic stays real, so real eigenvalues stay real. Ported unchanged from
//! the old `eigen.rs` onto the one matrix type and `driver::DirectSolver`.

use crate::linalg::csr::RCsr as Csr;
use crate::linalg::driver::DirectSolver;
use crate::linalg::faer_glue::clear_upper_vector_state;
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

/// Krylov basis cap. Memory at the peak of a thick restart is about `2.5 n dim` doubles (basis, its images and the kept Ritz block).
/// Above 40,000 unknowns the cap is `50e6 / n` (at most 1.2 GB of basis), clamped to `[4 nev + 24, 240]`: 240 vectors cost 0.48 GB
/// at `n = 50k` and 0.96 GB at `n = 200k`, inside the 7 GB budget of the smallest CI runner next to the factorisation.
fn max_dim_for(n: usize, nev: usize, opts: &EigOpts) -> usize {
    let cap = if opts.max_dim > 0 {
        opts.max_dim
    } else if n > 40_000 {
        let min_dim = (2 * nev + 16).min(n);
        let pref_lo = (4 * nev + 24).min(240);
        (50_000_000 / n.max(1)).clamp(pref_lo, 240).max(min_dim)
    } else {
        let min_dim = (2 * nev + 16).min(n);
        let pref_lo = (4 * nev + 24).min(600);
        (60_000_000 / n.max(1)).clamp(pref_lo, 600).max(min_dim)
    };
    cap.min(n)
}

fn worth_par(work: usize) -> bool {
    // a task on the shared pool costs about 10 microseconds, a few thousand multiply-adds
    work >= 100_000 && crate::par::threads() > 1
}

/// Rows per task of the element-wise block kernels ([`block_combine`], [`block_subtract`]); element-wise results do not depend on it.
const ROW_CHUNK: usize = 1024;

/// The block kernels stream every basis vector once per call. Waking the pool costs 50-150 us per region on a loaded many-core host
/// (`P1`: 24 threads ran the 12k-unknown strip 20x slower than 1), so they stay serial below ~1M multiply-adds.
fn worth_par_block(work: usize) -> bool {
    work >= (1 << 20) && crate::par::threads() > 1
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

/// `sum_k y_k q_k` with rows split in thread-invariant fixed [`CHUNK`] blocks (`ADR 11`); the reference [`block_combine`] matches.
#[cfg(test)]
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

/// `out[k][j] = <vs[k], ws[j]>`, each dot reduced in the fixed-chunk order of [`dot_chunked_serial`] (bit-identical to it for any
/// thread count, `ADR 11`); every `vs[k]` is streamed once for the whole block `ws`.
fn block_dots(vs: &[Vec<f64>], ws: &[&[f64]]) -> Vec<Vec<f64>> {
    let m = vs.len();
    let p = ws.len();
    if m == 0 {
        return Vec::new();
    }
    if p == 0 {
        return vec![Vec::new(); m];
    }
    let n = ws[0].len();
    par::chunk_map(m, worth_par_block(m * p * n), |k| {
        let a = &vs[k];
        let mut tot = vec![0.0f64; p];
        let mut s0 = 0;
        while s0 < n {
            let s1 = (s0 + CHUNK).min(n);
            let ac = &a[s0..s1];
            for (t, w) in tot.iter_mut().zip(ws) {
                let mut s = 0.0f64;
                for (&x, &y) in ac.iter().zip(&w[s0..s1]) {
                    s += x * y;
                }
                *t += s;
            }
            s0 = s1;
        }
        tot
    })
}

/// Splits every vector of `outs` into the same row chunks and regroups the pieces per chunk, so that one task updates a whole block
/// of vectors over one range of rows.
fn row_chunks(outs: &mut [Vec<f64>], chunk: usize) -> Vec<(usize, Vec<&mut [f64]>)> {
    let n = outs.first().map_or(0, Vec::len);
    let mut iters: Vec<_> = outs.iter_mut().map(|o| o.chunks_mut(chunk)).collect();
    (0..n.div_ceil(chunk))
        .map(|ci| {
            let pieces = iters
                .iter_mut()
                .map(|it| it.next().expect("vectors of one block have one length"))
                .collect();
            (ci * chunk, pieces)
        })
        .collect()
}

/// `out[j] = sum_i ys[j][i] vs[i]` for a block of coefficient vectors: per element the same order and zero skips as [`par_combine`]
/// (bit-identical to it, for any thread count), with every basis vector streamed once for the whole block.
fn block_combine(vs: &[Vec<f64>], ys: &[&[f64]], n: usize) -> Vec<Vec<f64>> {
    let mut outs = vec![vec![0.0f64; n]; ys.len()];
    if ys.is_empty() || n == 0 {
        return outs;
    }
    let work = vs.len() * ys.len() * n;
    let mut items = row_chunks(&mut outs, ROW_CHUNK);
    par::for_each_mut(&mut items, worth_par_block(work), |(r0, os)| {
        let r0 = *r0;
        let len = os[0].len();
        for (i, q) in vs.iter().enumerate() {
            let q = &q[r0..r0 + len];
            for (o, y) in os.iter_mut().zip(ys) {
                let yk = y.get(i).copied().unwrap_or(0.0);
                if yk != 0.0 {
                    for (x, &a) in o.iter_mut().zip(q) {
                        *x += yk * a;
                    }
                }
            }
        }
    });
    drop(items);
    outs
}

/// `ws[j] -= sum_k coef[k][j] vs[k]` with `coef` laid out as [`block_dots`] returns it: per element the same order and zero skips
/// as [`par_subtract`] (bit-identical to it, for any thread count).
fn block_subtract(ws: &mut [Vec<f64>], vs: &[Vec<f64>], coef: &[Vec<f64>]) {
    let p = ws.len();
    if p == 0 || vs.is_empty() {
        return;
    }
    let work = vs.len() * p * ws[0].len();
    let mut items = row_chunks(ws, ROW_CHUNK);
    par::for_each_mut(&mut items, worth_par_block(work), |(r0, os)| {
        let r0 = *r0;
        let len = os[0].len();
        for (q, ck) in vs.iter().zip(coef) {
            let q = &q[r0..r0 + len];
            for (o, &c) in os.iter_mut().zip(ck) {
                if c != 0.0 {
                    for (x, &a) in o.iter_mut().zip(q) {
                        *x -= c * a;
                    }
                }
            }
        }
    });
}

/// Two passes of block classical Gram-Schmidt (`BCGS2`) of `ws` against the orthonormal `vs`.
fn block_orthogonalize(ws: &mut [Vec<f64>], vs: &[Vec<f64>]) {
    if ws.is_empty() || vs.is_empty() {
        return;
    }
    for _pass in 0..2 {
        let refs: Vec<&[f64]> = ws.iter().map(Vec::as_slice).collect();
        let coef = block_dots(vs, &refs);
        block_subtract(ws, vs, &coef);
    }
}

/// Orthogonalises the block `cand` against the basis `v` (`BCGS2`) and then within itself (`CGS2`), appending every vector that keeps
/// more than `1e-10` of its norm while `v.len() < max_dim`.
fn extend_basis(v: &mut Vec<Vec<f64>>, mut cand: Vec<Vec<f64>>, max_dim: usize) {
    if cand.is_empty() {
        return;
    }
    let w0: Vec<f64> = cand.iter().map(|w| dot(w, w).sqrt()).collect();
    block_orthogonalize(&mut cand, v);
    let first = v.len();
    for (mut w, w0) in cand.into_iter().zip(w0) {
        if v.len() >= max_dim {
            break;
        }
        for _pass in 0..2 {
            let coef = par_dots(&v[first..], &w);
            par_subtract(&mut w, &v[first..], &coef);
        }
        let nrm = dot(&w, &w).sqrt();
        if nrm > 1e-10 * w0 && nrm > 0.0 {
            w.iter_mut().for_each(|x| *x /= nrm);
            v.push(w);
        }
    }
}

/// Real eigenvector of a real Ritz value: the complex coefficient vector rotated so that its largest entry is real.
fn rotate_real(vector: &[(f64, f64)]) -> Vec<f64> {
    let big = vector.iter().copied().fold((0.0f64, 0.0f64), |m, z| {
        if z.0.hypot(z.1) > m.0.hypot(m.1) {
            z
        } else {
            m
        }
    });
    let mag = big.0.hypot(big.1).max(1e-300);
    let (cr, ci) = (big.0 / mag, -big.1 / mag);
    vector.iter().map(|z| z.0 * cr - z.1 * ci).collect()
}

/// General real pencil `A x = lambda B x` with real eigenvalues wanted (A - sigma B must be
/// nonsingular), nearest to the real shift `sigma`. Eigenpairs whose Ritz value is complex are
/// skipped. Used for the (indefinite) mode-analysis pencil.
///
/// Block Krylov-Schur style iteration: block expansion with `OP = (A - sigma B)^{-1} B`, Rayleigh-Ritz on the full projection
/// `H = V^T OP V`, and an explicit thick restart that keeps about half of the basis (the wanted Ritz vectors first) and continues from
/// the newest block's images orthogonalised against the whole old basis, which span the residuals of every kept Ritz vector.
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
    let max_restarts = if n > 40_000 {
        24
    } else {
        (1600 / max_dim.max(1)).clamp(8, 32)
    };
    loop {
        cycles += 1;
        crate::progress::check()?;
        let before = v.len();
        // Block steps between two Rayleigh-Ritz extractions: one while the basis is small, more once it is large, so that the dense
        // `e x e` eigensolve (cubic in `e`) stays a small share of the work per added vector.
        let steps = 1 + before / 128;
        for step in 0..steps {
            let s0 = v.len();
            extend_basis(&mut v, std::mem::take(&mut cand), max_dim);
            if v.len() == s0 && step == 0 && s0 < max_dim {
                // Warm-start or invariant subspace exhausted before convergence: replenish with deterministic random directions
                let fresh: Vec<Vec<f64>> = (0..p.max(2))
                    .map(|_| (0..n).map(|_| rng.next()).collect())
                    .collect();
                extend_basis(&mut v, fresh, max_dim);
            }
            let s1 = v.len();
            if s1 == s0 {
                break;
            }
            let rhs: Vec<Vec<f64>> = (s0..s1).map(|j| b.matvec(&v[j])).collect();
            matvecs += rhs.len();
            ov.extend(solver.try_solve_many(&rhs)?);
            cand = ov[s0..s1].to_vec();
            if s1 + p > max_dim {
                break;
            }
        }
        let e = v.len();
        if e == before {
            break;
        }
        for row in h.iter_mut() {
            row.resize(e, 0.0);
        }
        h.resize(e, vec![0.0; e]);
        {
            let new_ov: Vec<&[f64]> = ov[before..e].iter().map(Vec::as_slice).collect();
            for (i, col) in block_dots(&v[..e], &new_ov).into_iter().enumerate() {
                h[i][before..e].copy_from_slice(&col);
            }
            if before > 0 {
                let new_v: Vec<&[f64]> = v[before..e].iter().map(Vec::as_slice).collect();
                for (j, row) in block_dots(&ov[..before], &new_v).into_iter().enumerate() {
                    for (ii, x) in row.into_iter().enumerate() {
                        h[before + ii][j] = x;
                    }
                }
            }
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
        // the wanted real Ritz values, nearest the shift first; a converged complex pair among the first ones stops the solver
        let mut sel: Vec<(f64, Vec<f64>)> = Vec::with_capacity(nev);
        let mut complex_stop = false;
        for (considered, &k) in idx.iter().enumerate() {
            if sel.len() >= nev || considered >= 3 * nev + 6 {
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
                    let parts = [yr.as_slice(), yi.as_slice()];
                    let xs = block_combine(&v[..e], &parts, n);
                    let os = block_combine(&ov[..e], &parts, n);
                    let (xr, xi, our, oui) = (&xs[0], &xs[1], &os[0], &os[1]);
                    let (mut rr, mut ri) = (0.0, 0.0);
                    for t in 0..n {
                        let a = our[t] - (re * xr[t] - im * xi[t]);
                        let b = oui[t] - (re * xi[t] + im * xr[t]);
                        rr += a * a;
                        ri += b * b;
                    }
                    let xn = (dot(xr, xr) + dot(xi, xi)).sqrt();
                    if (rr + ri).sqrt() / (re.hypot(im) * xn).max(1e-300) <= opts.tol {
                        complex_stop = true;
                        break;
                    }
                }
                continue;
            }
            sel.push((re, rotate_real(&ritz[k].vector)));
        }
        // Ritz vectors and residuals `OP x - theta x` of the selected values, in one sweep over the basis and one over its images
        let mut all_ok = true;
        {
            let ys: Vec<&[f64]> = sel.iter().map(|(_, y)| y.as_slice()).collect();
            let xs = block_combine(&v[..e], &ys, n);
            let rs = block_combine(&ov[..e], &ys, n);
            for ((&(re, _), mut x), mut r) in sel.iter().zip(xs).zip(rs) {
                for (rt, &xt) in r.iter_mut().zip(&x) {
                    *rt -= re * xt;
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
        }
        if complex_stop {
            out.complex_found = true;
            out.converged = false;
            finish_residuals(&mut out);
            return Ok(out);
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
            // Explicit thick-Ritz restart: keep about half of the basis (the wanted Ritz vectors first, so the spectral separation built
            // against the cladding continuum survives), orthonormalize the real Ritz coefficient vectors in `R^e`, and linearly combine
            // `(V, OV)` with zero extra triangular solves.
            let keep_target = (e / 2).max(2 * nev + p).min(e.saturating_sub(p)).max(nev);
            let mut coef_cols: Vec<Vec<f64>> = Vec::with_capacity(keep_target);
            let mut visited = vec![false; e];
            for &k in &idx {
                if visited[k] || coef_cols.len() >= keep_target {
                    continue;
                }
                let (re, im) = ritz[k].value;
                if im != 0.0 {
                    // Preserve real/imag subspace of complex conjugate pair without duplicating or splitting.
                    if coef_cols.len() + 2 > keep_target && !coef_cols.is_empty() {
                        break;
                    }
                    visited[k] = true;
                    if k + 1 < e && ritz[k + 1].value == (re, -im) {
                        visited[k + 1] = true;
                    } else if k > 0 && ritz[k - 1].value == (re, -im) {
                        visited[k - 1] = true;
                    }
                    let (yr, yi): (Vec<f64>, Vec<f64>) =
                        ritz[k].vector.iter().map(|z| (z.0, z.1)).unzip();
                    coef_cols.push(yr);
                    coef_cols.push(yi);
                    continue;
                }
                visited[k] = true;
                coef_cols.push(rotate_real(&ritz[k].vector));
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
            drop(out);
            // Continuation block: the images of the newest block orthogonalised against the whole old basis. In a block Krylov space
            // they span the residual `OP V - V H` of every kept Ritz vector (Krylov-Schur), so the next expansion keeps the full block
            // size `p`, unlike residuals of single Ritz vectors, which vanish as soon as some of the wanted modes converge.
            let mut next = std::mem::take(&mut cand);
            block_orthogonalize(&mut next, &v[..e]);
            let q_refs: Vec<&[f64]> = q_cols.iter().map(Vec::as_slice).collect();
            let v_new = block_combine(&v[..e], &q_refs, n);
            v = v_new;
            let ov_new = block_combine(&ov[..e], &q_refs, n);
            ov = ov_new;
            // `V_new^T OP V_new = Q^T H Q`
            let k_kept = q_cols.len();
            let hq: Vec<Vec<f64>> = (0..e)
                .map(|i| {
                    q_cols
                        .iter()
                        .map(|q| h[i][..e].iter().zip(q).map(|(a, b)| a * b).sum())
                        .collect()
                })
                .collect();
            let mut h_new = vec![vec![0.0; k_kept]; k_kept];
            for (a_i, qa) in q_cols.iter().enumerate() {
                for (c, hc) in h_new[a_i].iter_mut().enumerate() {
                    *hc = qa.iter().zip(&hq).map(|(x, row)| x * row[c]).sum();
                }
            }
            h = h_new;
            cand = next;
            continue;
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
/// Always `Par::Seq`: the projection is at most `max_dim` (<= 600) wide, far too small for a parallel Hessenberg QR. On the shared
/// pool (`dense_par_dim` engaged above 128) every implicit-shift sweep woke all workers, and on 24 threads the `e = 240` projections of
/// the 12k-unknown strip took 37.8 s instead of 0.26 s (`P1`); sequential is also thread-count invariant by construction (`ADR 11`).
fn eig_general(a: &[f64], n: usize) -> Result<Vec<GeneralEig>, String> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::evd::{evd_real, evd_scratch, ComputeEigenvectors};

    let m = faer::Mat::from_fn(n, n, |i, j| a[i * n + j]);
    let par = faer::Par::Seq;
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

    /// The block kernels reproduce the per-vector reference kernels to the bit, whether they run on the calling thread's shared pool
    /// (parallel above the threshold) or serially inside a one-thread pool (`ADR 11`).
    #[test]
    fn block_kernels_match_per_vector_kernels_bit_for_bit() {
        let n = 50_003;
        let m = 24;
        let p = 4;
        let mut rng = Rng(0x0BAD_5EED_1234_5678);
        let vs: Vec<Vec<f64>> = (0..m)
            .map(|_| (0..n).map(|_| rng.next()).collect())
            .collect();
        let ws: Vec<Vec<f64>> = (0..p)
            .map(|_| (0..n).map(|_| rng.next()).collect())
            .collect();
        let mut ys: Vec<Vec<f64>> = (0..p)
            .map(|_| (0..m).map(|_| rng.next()).collect())
            .collect();
        ys[1][3] = 0.0; // a zero coefficient is skipped by both
        let refs: Vec<&[f64]> = ws.iter().map(Vec::as_slice).collect();
        let yrefs: Vec<&[f64]> = ys.iter().map(Vec::as_slice).collect();

        let (d_ref, c_ref, s_ref) = in_pool(1, || {
            let d: Vec<Vec<f64>> = ws.iter().map(|w| par_dots(&vs, w)).collect();
            let c: Vec<Vec<f64>> = ys.iter().map(|y| par_combine(&vs, y, n)).collect();
            let s: Vec<Vec<f64>> = ws
                .iter()
                .zip(&d)
                .map(|(w, dj)| {
                    let mut w = w.clone();
                    par_subtract(&mut w, &vs, dj);
                    w
                })
                .collect();
            (d, c, s)
        });
        let bits =
            |v: &[Vec<f64>]| -> Vec<u64> { v.iter().flatten().map(|x| x.to_bits()).collect() };
        for run in 0..2 {
            let go = || {
                let d = block_dots(&vs, &refs);
                let c = block_combine(&vs, &yrefs, n);
                let mut s = ws.clone();
                block_subtract(&mut s, &vs, &d);
                (d, c, s)
            };
            let (d, c, s) = if run == 0 { go() } else { in_pool(1, go) };
            let d_t: Vec<Vec<f64>> = (0..p)
                .map(|j| d.iter().map(|row| row[j]).collect())
                .collect();
            assert_eq!(bits(&d_t), bits(&d_ref), "block_dots differs (run {run})");
            assert_eq!(bits(&c), bits(&c_ref), "block_combine differs (run {run})");
            assert_eq!(bits(&s), bits(&s_ref), "block_subtract differs (run {run})");
        }
    }

    /// `P1` restart regression: a clustered spectrum under a tight basis cap needs many thick restarts. Keeping half the basis and
    /// continuing from the full residual block converges in a bounded number of cycles, to the bit across thread counts.
    #[test]
    fn eigs_general_thick_restart_keeps_block_and_converges_on_a_cluster() {
        let n = 600usize;
        let mut trips = Vec::new();
        for i in 0..n {
            // four separated values near the shift, then a dense cluster just behind them (the cladding continuum of a waveguide)
            let d = if i < 4 {
                1.0 + 0.05 * i as f64
            } else {
                1.3 + 5e-3 * i as f64
            };
            trips.push((i, i, d));
            if i + 1 < n {
                trips.push((i, i + 1, -0.02));
                trips.push((i + 1, i, -0.005));
            }
        }
        let a = Csr::from_triplets(n, n, &trips).unwrap();
        let b = Csr::from_triplets(n, n, &(0..n).map(|i| (i, i, 1.0)).collect::<Vec<_>>()).unwrap();
        let opts = EigOpts {
            tol: 1e-10,
            max_dim: 40,
            block: 4,
        };
        let p1 = in_pool(1, || eigs_general(&a, &b, 0.9, 6, &opts).expect("serial"));
        let p4 = in_pool(4, || {
            eigs_general(&a, &b, 0.9, 6, &opts).expect("4 threads")
        });
        assert!(
            p1.converged,
            "not converged after {} cycles: {:?}",
            p1.restarts, p1.residuals
        );
        assert_eq!(p1.values.len(), 6);
        assert!(p1.residuals.iter().all(|&r| r < 1e-9), "{:?}", p1.residuals);
        assert!(p1.restarts <= 120, "{} cycles", p1.restarts);
        assert_eq!(
            p1.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            p4.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn max_dim_cap_for_large_problems_stays_within_memory_budget() {
        let o = EigOpts::default();
        assert_eq!(max_dim_for(12_345, 4, &o), 600);
        assert_eq!(max_dim_for(49_673, 4, &o), 240);
        assert_eq!(max_dim_for(200_000, 4, &o), 240);
        // PH11: large `nev` on both small and >40k problems must never panic in `clamp(min, max)`.
        assert_eq!(max_dim_for(50_000, 90, &o), 240);
        assert_eq!(max_dim_for(50_000, 150, &o), 316);
        assert_eq!(max_dim_for(500, 150, &o), 500);
        // 2.5 n dim doubles at the restart peak stays under ~1.2 GB for every size above the small-problem branch
        for n in [40_001usize, 100_000, 200_000, 400_000, 1_000_000] {
            let dim = max_dim_for(n, 4, &o);
            assert!(2.5 * (n * dim * 8) as f64 <= 1.25e9, "n = {n}: dim {dim}");
        }
    }
}
