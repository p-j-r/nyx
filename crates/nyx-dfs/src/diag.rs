// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified `SolverDiagnostics`, `NumericalErrorBudget`, and checked linear solver helpers for `nyx-dfs`.

use femcore::fem::{amg_wanted, free_dofs, AmgSystem};
use femcore::linalg::amg_elastic::AmgOptions;
use femcore::linalg::csr::RCsr as Csr;
use femcore::linalg::driver::{backward_residual_many, DirectSolveCheck, DirectSolver};
use femcore::props::LinearSolver;
use nyx_physics::{DiagBuilder, DiagnosticSeverity, Discretisation, NumericalErrorBudget, SolverDiagnostics};
use std::ops::{Deref, DerefMut};

/// Accumulator for solver telemetry and error-budget construction across `nyx-dfs` studies.
#[derive(Clone, Debug)]
pub(crate) struct DfsDiag(pub DiagBuilder);

impl Deref for DfsDiag {
    type Target = DiagBuilder;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for DfsDiag {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl DfsDiag {
    pub(crate) fn new(solver_kind: impl Into<String>) -> Self {
        Self(
            DiagBuilder::new(solver_kind)
                .with_high_residual_error_tol(1e-3)
                .with_floor_label("discretization/temporal error"),
        )
    }

    pub(crate) fn absorb_direct(&mut self, chk: &DirectSolveCheck) {
        self.0.absorb_direct(chk);
    }

    pub(crate) fn finish(self) -> (SolverDiagnostics, NumericalErrorBudget) {
        self.0.finish()
    }
}

/// Solves a Dirichlet-constrained SPD linear system via `DirectSolver::try_solve_checked`.
pub(crate) fn solve_spd_direct_checked(
    k: &Csr,
    f: &[f64],
    fixed: &[usize],
    vals: &[f64],
) -> Result<(Vec<f64>, DirectSolveCheck, usize), String> {
    let n = k.nrows();
    let mut u = vec![0.0; n];
    for (&d, &v) in fixed.iter().zip(vals) {
        u[d] = v;
    }
    let free = free_dofs(n, fixed);
    let n_free = free.len();
    if n_free == 0 {
        let zero_a = Csr::zeros(0, 0);
        let dummy_chk = DirectSolveCheck {
            algebraic_residual: 0.0,
            rcond_estimate: None,
            stats: DirectSolver::new(&Csr::from_triplets(1, 1, &[(0, 0, 1.0)]).unwrap(), true)?.stats(),
            diagnostics: Default::default(),
            cholesky_fallbacks: 0,
            pivot_growth: 1.0,
            solver_kind: "direct_chol",
        };
        let _ = zero_a;
        return Ok((u, dummy_chk, 0));
    }
    let kff = k.submatrix(&free, &free);
    let rhs: Vec<f64> = if fixed.is_empty() || vals.iter().all(|&v| v == 0.0) {
        free.iter().map(|&i| f[i]).collect()
    } else {
        let kfx = k.submatrix(&free, fixed);
        let kx = kfx.matvec(vals);
        free.iter().enumerate().map(|(a, &i)| f[i] - kx[a]).collect()
    };
    let solver = DirectSolver::new(&kff, true)?;
    let (u_free, chk) = solver.try_solve_checked(&kff, &rhs)?;
    for (a, &i) in free.iter().enumerate() {
        u[i] = u_free[a];
    }
    Ok((u, chk, n_free))
}

#[allow(clippy::too_many_arguments)]
fn solve_spd_with_amg_or_direct(
    use_amg: bool,
    solver_pref: LinearSolver,
    k: &Csr,
    f: &[f64],
    fixed: &[usize],
    values: &[f64],
    tol: f64,
    build_amg: impl FnOnce() -> Result<AmgSystem, String>,
    direct_label: &str,
) -> Result<(Vec<f64>, Option<String>, DfsDiag), String> {
    let n = k.nrows();
    let free = free_dofs(n, fixed);
    let n_free = free.len();
    if n_free == 0 {
        let mut u = vec![0.0; n];
        for (&d, &v) in fixed.iter().zip(values) {
            u[d] = v;
        }
        return Ok((u, Some("0 free dofs: determined by boundary constraints".into()), DfsDiag::new("direct_chol")));
    }

    if use_amg {
        let sys = match build_amg() {
            Ok(s) => s,
            Err(err) if solver_pref == LinearSolver::Auto || n_free <= 50_000 => {
                let (u, chk, _) = solve_spd_direct_checked(k, f, fixed, values)?;
                let mut diag = DfsDiag::new(chk.solver_kind);
                diag.absorb_direct(&chk);
                diag.push_warning(
                    "amg_fallback_to_direct",
                    DiagnosticSeverity::Warning,
                    format!("AMG-CG setup failed ({err}); fell back to direct Cholesky"),
                );
                let note = format!("AMG-CG setup failed; direct Cholesky fallback ({n_free} {direct_label})");
                return Ok((u, Some(note), diag));
            }
            Err(err) => return Err(err),
        };
        let mut uvec = vec![0.0; n];
        for (&d, &v) in fixed.iter().zip(values) {
            uvec[d] = v;
        }
        let ku = k.matvec(&uvec);
        let rhs_full: Vec<f64> = (0..n).map(|i| f[i] - ku[i]).collect();
        let fv: Vec<(usize, f64)> = fixed.iter().copied().zip(values.iter().copied()).collect();
        let (mut x, its, rel) = sys.solve_with(None, &rhs_full, &fv, tol, 800);
        femcore::progress::check()?;
        for (&d, &v) in fixed.iter().zip(values) {
            x[d] = v;
        }
        let kff = k.submatrix(&free, &free);
        let rhs_free: Vec<f64> = if fixed.is_empty() || values.iter().all(|&v| v == 0.0) {
            free.iter().map(|&i| f[i]).collect()
        } else {
            let kfx = k.submatrix(&free, fixed);
            let kx = kfx.matvec(values);
            free.iter().enumerate().map(|(a, &i)| f[i] - kx[a]).collect()
        };
        let x_free: Vec<f64> = free.iter().map(|&i| x[i]).collect();
        let bw_rel = backward_residual_many(&kff, std::slice::from_ref(&rhs_free), std::slice::from_ref(&x_free));
        let max_rel = rel.max(bw_rel);
        let mut diag = DfsDiag::new("amg_pcg");
        if max_rel.is_finite() && max_rel <= tol * 2.0 {
            diag.record_amg(its, max_rel, true);
            let note = format!(
                "AMG-CG ({} levels {:?}, {} iterations, residual {:.1e})",
                sys.n_levels(),
                sys.sizes(),
                its,
                max_rel
            );
            return Ok((x, Some(note), diag));
        }
        if solver_pref == LinearSolver::Auto || n_free <= 50_000 {
            let direct_solver = DirectSolver::new(&kff, true)?;
            let (u_free, chk) = direct_solver.try_solve_checked(&kff, &rhs_free)?;
            let mut u = vec![0.0; n];
            for (&d, &v) in fixed.iter().zip(values) {
                u[d] = v;
            }
            for (a, &i) in free.iter().enumerate() {
                u[i] = u_free[a];
            }
            diag.absorb_direct(&chk);
            diag.push_warning(
                "amg_fallback_to_direct",
                DiagnosticSeverity::Warning,
                format!(
                    "AMG-CG residual {max_rel:.2e} exceeded tight bound {:.2e}; fell back to direct Cholesky",
                    tol * 2.0
                ),
            );
            let note = format!(
                "AMG-CG residual {max_rel:.2e} exceeded 2*tol; direct Cholesky fallback ({n_free} {direct_label})"
            );
            return Ok((u, Some(note), diag));
        }
        diag.record_amg(its, max_rel, false);
        diag.push_warning(
            "amg_not_converged",
            DiagnosticSeverity::Error,
            format!(
                "AMG-CG failed to reach 2*tol ({:.2e}): residual = {max_rel:.2e} after {its} iterations",
                tol * 2.0
            ),
        );
        let note = format!("AMG-CG NOT converged ({its} iterations, residual {max_rel:.2e} > {:.2e})", tol * 2.0);
        return Ok((x, Some(note), diag));
    }

    let (u, chk, n_free) = solve_spd_direct_checked(k, f, fixed, values)?;
    let mut diag = DfsDiag::new(chk.solver_kind);
    diag.absorb_direct(&chk);
    let note = format!("direct Cholesky ({n_free} {direct_label}, eps_alg = {:.2e})", chk.algebraic_residual);
    Ok((u, Some(note), diag))
}

/// Solves `K u = f` with `u[fixed] = values` via AMG-CG or direct sparse Cholesky, enforcing
/// `worst_rel <= tol * 2.0` on iterative solves (falling back to direct if `Auto` or affordable,
/// else marking `converged = false` + Error warning) and populating [`DfsDiag`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_spd_checked(
    mesh: &Discretisation,
    order: usize,
    ncomp: usize,
    solver_pref: LinearSolver,
    k: &Csr,
    f: &[f64],
    fixed: &[usize],
    values: &[f64],
    tol: f64,
    line_smooth: bool,
) -> Result<(Vec<f64>, Option<String>, DfsDiag), String> {
    let n = k.nrows();
    let n_free = n.saturating_sub(fixed.len());
    let use_amg = match solver_pref {
        LinearSolver::Direct => false,
        LinearSolver::Iterative => true,
        LinearSolver::Auto => amg_wanted(mesh.dim, n_free),
    };
    let opts = AmgOptions { line_smooth, ..Default::default() };
    solve_spd_with_amg_or_direct(
        use_amg,
        solver_pref,
        k,
        f,
        fixed,
        values,
        tol,
        || AmgSystem::new_with(mesh, order, ncomp, k, fixed, opts),
        "free dofs",
    )
}

/// Solves a real SPD system `K u = f` with Dirichlet constraints `(fixed, vals)` on a
/// `MixedDiscretisation` using `AmgSystem::new_from_coords` (for `Iterative` or large `Auto`)
/// or direct sparse Cholesky.
pub(crate) fn solve_spd_mixed_checked(
    solver_pref: LinearSolver,
    dim: usize,
    coords: &[f64],
    k: &Csr,
    f: &[f64],
    fixed: &[usize],
    vals: &[f64],
) -> Result<(Vec<f64>, Option<String>, DfsDiag), String> {
    let n = k.nrows();
    let n_free = n.saturating_sub(fixed.len());
    let use_amg = match solver_pref {
        LinearSolver::Direct => false,
        LinearSolver::Iterative => true,
        LinearSolver::Auto => n_free >= 12_000,
    };
    solve_spd_with_amg_or_direct(
        use_amg,
        solver_pref,
        k,
        f,
        fixed,
        vals,
        1e-10,
        || AmgSystem::new_from_coords(dim, coords, dim, 1, k, fixed, AmgOptions::default()),
        "free mixed-cell dofs",
    )
}

/// Checked replacement for `AmgSystem::solve_free` accepting `matrix: Option<&Csr>`, `n`, and `free`,
/// returning `(u_free, iterations, final_rel_residual)`.
pub(crate) fn amg_solve_free_checked(
    sys: &AmgSystem,
    matrix: Option<&Csr>,
    n: usize,
    free: &[usize],
    b_free: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<(Vec<f64>, usize, f64), String> {
    let mut b = vec![0.0; n];
    for (a, &i) in free.iter().enumerate() {
        b[i] = b_free[a];
    }
    let (x, its, rel) = sys.solve_with(matrix, &b, &[], tol, max_iter);
    femcore::progress::check()?;
    Ok((free.iter().map(|&i| x[i]).collect(), its, rel))
}
