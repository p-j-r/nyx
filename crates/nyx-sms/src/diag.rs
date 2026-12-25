// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified `SolverDiagnostics` and `NumericalErrorBudget` builders for `nyx-sms`.

use femcore::linalg::csr::{c, CCsr, Csr, C};
use femcore::linalg::dense::Dense;
use femcore::linalg::driver::{dense_gen_eigh, CEigPairs, DirectSolveCheck, EigPairs};
use femcore::linalg::faer_glue::generalized_eig_c64;
use femcore::linalg::scalar::Scalar as LinalgScalar;
use nyx_physics::{
    DiagBuilder, DiagnosticSeverity, DiagnosticWarning, NumericalErrorBudget, SolveResult, SolverDiagnostics,
};
use std::ops::{Deref, DerefMut};

/// Maximum reduced mechanical / free DOF count eligible for dense eigensolver fallback when `nev` is close to `n`.
pub(crate) const SMALL_DENSE_EIG_MAX_N: usize = 256;

/// Accumulator for solver telemetry and error-budget construction across `nyx-sms` studies.
#[derive(Clone, Debug)]
pub(crate) struct SmsDiag(pub DiagBuilder);

impl Deref for SmsDiag {
    type Target = DiagBuilder;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for SmsDiag {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl SmsDiag {
    pub(crate) fn new(solver_kind: impl Into<String>) -> Self {
        Self(DiagBuilder::new(solver_kind))
    }

    pub(crate) fn absorb_direct(&mut self, chk: &DirectSolveCheck) {
        self.0.absorb_direct(chk);
    }

    pub(crate) fn from_eig_pairs(solver_kind: impl Into<String>, pairs: &EigPairs) -> Self {
        Self(DiagBuilder::from_eig_pairs(solver_kind, pairs))
    }

    #[allow(dead_code)]
    pub(crate) fn from_complex_eig_pairs(solver_kind: impl Into<String>, pairs: &CEigPairs) -> Self {
        Self(DiagBuilder::from_complex_eig_pairs(solver_kind, pairs))
    }

    pub(crate) fn finish(self) -> (SolverDiagnostics, NumericalErrorBudget) {
        self.0.finish()
    }
}

/// Rigal-Gaches normwise generalized eigenproblem backward error
/// `||A x - lambda B x||_2 / ((||A||_F + |lambda| ||B||_F) ||x||_2 + 1e-300)`.
/// Remains small (`O(eps_mach)`) for exact zero / rigid-body modes where vectorwise `||A x||` vanishes.
pub(crate) fn rigal_gaches_complex_residuals(
    a: &femcore::linalg::csr::CCsr,
    b: &femcore::linalg::csr::CCsr,
    values: &[femcore::linalg::csr::C],
    vectors: &[Vec<femcore::linalg::csr::C>],
) -> Vec<f64> {
    let n = a.nrows();
    if values.is_empty() || n == 0 {
        return Vec::new();
    }
    let a_fro = a.values().iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
    let b_fro = b.values().iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
    let mut ax = vec![femcore::linalg::csr::C::new(0.0, 0.0); n];
    let mut bx = vec![femcore::linalg::csr::C::new(0.0, 0.0); n];
    values
        .iter()
        .zip(vectors)
        .map(|(&lam, x)| {
            let x_norm = x.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            if x_norm <= 0.0 || !x_norm.is_finite() || !lam.is_finite() {
                return f64::INFINITY;
            }
            a.spmv(x, &mut ax);
            b.spmv(x, &mut bx);
            let rr2: f64 = ax.iter().zip(&bx).map(|(&ai, &bi)| (ai - lam * bi).norm_sqr()).sum();
            let denom = (a_fro + lam.norm() * b_fro) * x_norm + 1e-300;
            rr2.sqrt() / denom
        })
        .collect()
}

/// Real Rigal-Gaches normwise generalized eigenproblem backward error
/// `||A x - lambda B x||_2 / ((||A||_F + |lambda| ||B||_F) ||x||_2 + 1e-300)`.
pub(crate) fn rigal_gaches_real_residuals(
    a: &Csr<f64>,
    b: &Csr<f64>,
    values: &[f64],
    vectors: &[Vec<f64>],
) -> Vec<f64> {
    let n = a.nrows();
    if values.is_empty() || n == 0 {
        return Vec::new();
    }
    let a_fro = a.values().iter().map(|v| v * v).sum::<f64>().sqrt();
    let b_fro = b.values().iter().map(|v| v * v).sum::<f64>().sqrt();
    let mut ax = vec![0.0; n];
    let mut bx = vec![0.0; n];
    values
        .iter()
        .zip(vectors)
        .map(|(&lam, x)| {
            let x_norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            if x_norm <= 0.0 || !x_norm.is_finite() || !lam.is_finite() {
                return f64::INFINITY;
            }
            a.spmv(x, &mut ax);
            b.spmv(x, &mut bx);
            let rr2: f64 = ax.iter().zip(&bx).map(|(&ai, &bi)| (ai - lam * bi).powi(2)).sum();
            let denom = (a_fro + lam.abs() * b_fro) * x_norm + 1e-300;
            rr2.sqrt() / denom
        })
        .collect()
}

/// Validates requested `n_modes` against reduced DOF count `n_dofs`, allowing `1 <= n_modes <= n_dofs`
/// when `n_dofs <= SMALL_DENSE_EIG_MAX_N` (via dense eigensolver fallback).
pub(crate) fn check_mode_count_for_dofs(n_modes: usize, n_dofs: usize, dof_label: &str) -> Result<(), String> {
    if n_dofs == 0 {
        return Err(format!("no {dof_label} remain"));
    }
    if n_modes < 1
        || (n_dofs <= SMALL_DENSE_EIG_MAX_N && n_modes > n_dofs)
        || (n_dofs > SMALL_DENSE_EIG_MAX_N && n_modes + 1 >= n_dofs)
    {
        return Err(format!("number of modes must be between 1 and the number of {dof_label}"));
    }
    Ok(())
}

/// True when a small-DOF system (`n <= 256`) lacks Krylov subspace headroom for `nev` modes and should use a dense solver.
#[inline]
pub(crate) fn use_small_dense_gep(n: usize, nev: usize) -> bool {
    n <= SMALL_DENSE_EIG_MAX_N && (n < nev + 2 || n < nev + nev.min(8) + 2 || nev + 1 >= n)
}

/// Dense symmetric-definite generalized eigensolve `K x = lambda M x` (`M` SPD) for `n <= 256`.
pub(crate) fn dense_gep_real_spd(k: &Csr<f64>, m: &Csr<f64>, sigma: f64, nev: usize) -> Result<EigPairs, String> {
    let n = k.nrows();
    let mut k_d = vec![0.0; n * n];
    let mut m_d = vec![0.0; n * n];
    for i in 0..n {
        let (kc, kv) = k.row(i);
        for (&col, &val) in kc.iter().zip(kv) {
            k_d[i * n + col as usize] += val;
        }
        let (mc, mv) = m.row(i);
        for (&col, &val) in mc.iter().zip(mv) {
            m_d[i * n + col as usize] += val;
        }
    }
    let (vals_all, vecs_all) = dense_gen_eigh(&k_d, &m_d, n)?;
    let mut order: Vec<usize> = (0..vals_all.len()).filter(|&i| vals_all[i].is_finite()).collect();
    if sigma > 0.0 {
        order.sort_by(|&a, &b| {
            (vals_all[a] - sigma)
                .abs()
                .total_cmp(&(vals_all[b] - sigma).abs())
                .then_with(|| vals_all[a].total_cmp(&vals_all[b]))
        });
    } else {
        order.sort_by(|&a, &b| vals_all[a].total_cmp(&vals_all[b]));
    }
    order.truncate(nev);
    order.sort_by(|&a, &b| vals_all[a].total_cmp(&vals_all[b]));
    let values: Vec<f64> = order.iter().map(|&i| vals_all[i]).collect();
    let vectors: Vec<Vec<f64>> = order.iter().map(|&i| vecs_all[i].clone()).collect();
    let residuals = rigal_gaches_real_residuals(k, m, &values, &vectors);
    Ok(EigPairs { values, vectors, residuals, dim: n, restarts: 0, matvecs: 0, converged: true, complex_found: false })
}

/// Dense complex generalized eigensolve `A x = lambda B x` for `n <= 256`.
pub(crate) fn dense_gep_complex(
    a: &CCsr,
    b: &CCsr,
    sigma: C,
    nev: usize,
    sort_lowest_re: bool,
) -> Result<CEigPairs, String> {
    let n = a.nrows();
    let mut a_d = Dense::zeros(n, n);
    let mut b_d = Dense::zeros(n, n);
    for i in 0..n {
        let (ac, av) = a.row(i);
        for (&col, &val) in ac.iter().zip(av) {
            let j = col as usize;
            a_d[(i, j)] += val;
        }
        let (bc, bv) = b.row(i);
        for (&col, &val) in bc.iter().zip(bv) {
            let j = col as usize;
            b_d[(i, j)] += val;
        }
    }
    let (lams, ur) =
        generalized_eig_c64(&a_d, &b_d).map_err(|e| format!("dense complex generalized eigensolver failed: {e:?}"))?;
    let mut cand: Vec<(C, Vec<C>)> = Vec::with_capacity(n);
    for (j, &lam) in lams.iter().enumerate() {
        if !lam.re.is_finite() || !lam.im.is_finite() {
            continue;
        }
        let mut v: Vec<C> = (0..n).map(|i| ur[(i, j)]).collect();
        let vn = v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if vn <= 1e-300 || !vn.is_finite() {
            continue;
        }
        for z in &mut v {
            *z /= vn;
        }
        cand.push((lam, v));
    }
    if sort_lowest_re {
        cand.sort_by(|a, b| a.0.re.total_cmp(&b.0.re));
    } else {
        cand.sort_by(|a, b| (a.0 - sigma).norm().total_cmp(&(b.0 - sigma).norm()));
    }
    cand.truncate(nev);
    let values: Vec<C> = cand.iter().map(|(l, _)| *l).collect();
    let vectors: Vec<Vec<C>> = cand.into_iter().map(|(_, v)| v).collect();
    let residuals = rigal_gaches_complex_residuals(a, b, &values, &vectors);
    Ok(CEigPairs { values, vectors, residuals, dim: n, restarts: 0, matvecs: 0, converged: true })
}

/// Dense `2n x 2n` companion solve for `(K + s A1 + s^2 A2) u = 0` when `n <= 256`.
pub(crate) fn dense_qep_companion(k: &CCsr, a1: &CCsr, a2: &CCsr, s0: C) -> Result<CEigPairs, String> {
    let n = k.nrows();
    let n2 = 2 * n;
    let mut a_comp = Dense::zeros(n2, n2);
    let mut b_comp = Dense::zeros(n2, n2);
    for i in 0..n {
        a_comp[(i, n + i)] = c(1.0, 0.0);
        b_comp[(i, i)] = c(1.0, 0.0);
        let (kc, kv) = k.row(i);
        for (&col, &val) in kc.iter().zip(kv) {
            let j = col as usize;
            a_comp[(n + i, j)] -= val;
        }
        let (c1, v1) = a1.row(i);
        for (&col, &val) in c1.iter().zip(v1) {
            let j = col as usize;
            a_comp[(n + i, n + j)] -= val;
        }
        let (c2, v2) = a2.row(i);
        for (&col, &val) in c2.iter().zip(v2) {
            let j = col as usize;
            b_comp[(n + i, n + j)] += val;
        }
    }
    let (lams, ur) =
        generalized_eig_c64(&a_comp, &b_comp).map_err(|e| format!("dense companion QEP eigensolver failed: {e:?}"))?;
    let mut cand: Vec<(C, Vec<C>)> = Vec::with_capacity(n2);
    for (j, &s) in lams.iter().enumerate() {
        if !s.re.is_finite() || !s.im.is_finite() {
            continue;
        }
        let mut u: Vec<C> = (0..n).map(|i| ur[(i, j)]).collect();
        let un = u.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if un <= 1e-300 || !un.is_finite() {
            continue;
        }
        for z in &mut u {
            *z /= un;
        }
        cand.push((s, u));
    }
    cand.sort_by(|a, b| (a.0 - s0).norm().total_cmp(&(b.0 - s0).norm()));
    let values: Vec<C> = cand.iter().map(|(s, _)| *s).collect();
    let residuals = vec![0.0; values.len()];
    let vectors: Vec<Vec<C>> = cand.into_iter().map(|(_, u)| u).collect();
    Ok(CEigPairs { values, vectors, residuals, dim: n2, restarts: 0, matvecs: 0, converged: true })
}

/// Characteristic `omega^2` scale from the median positive finite `|K_ii| / |M_ii|` diagonal ratio.
pub(crate) fn estimate_omega2_scale<T: LinalgScalar>(k: &Csr<T>, m: &Csr<T>) -> f64 {
    let n = k.nrows().min(m.nrows());
    let mut ratios = Vec::with_capacity(n);
    let kd = k.diagonal();
    let md = m.diagonal();
    for i in 0..n {
        let m_ii = md[i].modulus();
        let k_ii = kd[i].modulus();
        if m_ii > 1e-300 && k_ii > 0.0 && k_ii.is_finite() && m_ii.is_finite() {
            ratios.push(k_ii / m_ii);
        }
    }
    if ratios.is_empty() {
        return 1.0;
    }
    ratios.sort_by(|a, b| a.total_cmp(b));
    ratios[ratios.len() / 2].max(1.0)
}

/// Scaled negative shift `sigma < 0` when `f_search <= 0`: regularizes exact rigid-body zero modes
/// well above assembly roundoff while keeping `|theta_elastic / theta_rigid| ~ 1e-6 >> 1e-15`.
#[inline]
pub(crate) fn zero_search_shift<T: LinalgScalar>(k: &Csr<T>, m: &Csr<T>) -> f64 {
    -1e-6 * estimate_omega2_scale(k, m)
}

/// Emits `"ignored_residual_stress"` warning whenever `residual_stress` is set on `problem` while
/// linearized prestress (`prestress = true` on `eigenfrequency` / `modes` / `axisymmetric_eigenfrequency`) is inactive.
pub(crate) fn maybe_warn_ignored_residual_stress(problem: &crate::problem::Problem, result: &mut SolveResult) {
    let prestress_active = problem.prestress
        && matches!(
            problem.study,
            crate::problem::Study::Eigenfrequency { .. }
                | crate::problem::Study::Modes { .. }
                | crate::problem::Study::AxisymmetricEigenfrequency { .. }
        );
    if !prestress_active && problem.has_residual_stress() {
        let diag = result.diagnostics.get_or_insert_with(SolverDiagnostics::default);
        if !diag.warnings.iter().any(|w| w.code == "ignored_residual_stress") {
            let msg = "material property 'residual_stress' is ignored without prestress = true on 'eigenfrequency', 'modes', or 'axisymmetric_eigenfrequency'";
            diag.warnings.push(DiagnosticWarning {
                code: "ignored_residual_stress".into(),
                severity: DiagnosticSeverity::Warning,
                message: msg.into(),
            });
            result.log.push(msg.into());
        }
    }
}

/// Emits a structured `"fewer_modes_found"` warning whenever an SMS eigenmode study returns
/// fewer modes than requested (`P2-4`).
pub(crate) fn maybe_warn_fewer_modes(problem: &crate::problem::Problem, result: &mut SolveResult) {
    let requested = match problem.study {
        crate::problem::Study::Eigenfrequency { n_modes, .. }
        | crate::problem::Study::AxisymmetricEigenfrequency { n_modes, .. }
        | crate::problem::Study::Modes { n_modes, .. } => n_modes,
        _ => return,
    };
    let found = result.solutions.len();
    if found >= requested {
        return;
    }
    let diag = result.diagnostics.get_or_insert_with(SolverDiagnostics::default);
    if diag.warnings.iter().any(|w| w.code == "fewer_modes_found") {
        return;
    }
    let msg = format!("requested {requested} mode(s) from the {} study, found {found}", problem.study.kind());
    diag.warnings.push(DiagnosticWarning {
        code: "fewer_modes_found".into(),
        severity: DiagnosticSeverity::Warning,
        message: msg.clone(),
    });
    result.log.push(format!("warning: {msg}"));
}

/// Emits `"inactive_pml_direction"` warning whenever a Cartesian `pml` condition has `x = y = z = "off"`
/// (or another coordinate topology has no active stretching direction).
pub(crate) fn maybe_warn_inactive_pml(problem: &crate::problem::Problem, result: &mut SolveResult) {
    let mut inactive: Vec<i32> =
        problem.materials.pml.iter().filter(|(_, p)| !p.is_active()).map(|(&d, _)| d).collect();
    if inactive.is_empty() {
        return;
    }
    inactive.sort_unstable();
    let diag = result.diagnostics.get_or_insert_with(SolverDiagnostics::default);
    if diag.warnings.iter().any(|w| w.code == "inactive_pml_direction") {
        return;
    }
    let msg = format!(
        "pml condition on domain(s) {inactive:?} has no active absorbing direction (x, y, z are all 'off', so it behaves as an ordinary solid; set e.g. z='minus' or coord='cylindrical'/'spherical')"
    );
    diag.warnings.push(DiagnosticWarning {
        code: "inactive_pml_direction".into(),
        severity: DiagnosticSeverity::Warning,
        message: msg.clone(),
    });
    result.log.push(format!("warning: {msg}"));
}

/// Populates `physics` / `study` if unset and attaches cross-study diagnostics such as `ignored_residual_stress`,
/// `inactive_pml_direction`, and `fewer_modes_found`.
pub(crate) fn finalize_sms_result(problem: &crate::problem::Problem, result: &mut SolveResult) {
    if result.physics.is_empty() {
        result.physics = "sms".into();
    }
    if result.study.is_empty() {
        result.study = problem.study.kind().into();
    }
    maybe_warn_ignored_residual_stress(problem, result);
    maybe_warn_inactive_pml(problem, result);
    maybe_warn_fewer_modes(problem, result);
}
