// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
#![allow(clippy::needless_range_loop)] // index loops mirror the mathematics in these tests
use crate::common;

use common::*;
use femcore::linalg::basis::Basis;
use femcore::linalg::csr::{laplacian_1d, laplacian_2d, mass_1d};
use femcore::linalg::direct::{
    Definiteness, FactorStats, ShiftInvertOperator, ShiftedFactorization, ShiftedSolver,
    ThreadPolicy, Used,
};
use femcore::linalg::eps::{krylov_schur, EpsOptions, EpsReason, Kind, Which};
use femcore::linalg::faer_glue::FaerScalar;
use femcore::linalg::linop::LinearOperator;
use femcore::linalg::problem::Symmetry;
use femcore::linalg::vecops::norm2;
use femcore::linalg::{Csr, Scalar, C64};

struct ShiftInvertHarness<'p, T: FaerScalar> {
    a: &'p Csr<T>,
    b: Option<&'p Csr<T>>,
    symmetry: Symmetry,
    solver: ShiftedFactorization<T>,
    opts: EpsOptions,
    theta_convergence: bool,
}

struct TestEigenPairs<T: Scalar> {
    values: Vec<C64>,
    residuals: Vec<f64>,
    converged: bool,
    ncv: usize,
    restarts: usize,
    factor_stats: FactorStats,
    #[allow(dead_code)]
    vectors: Basis<T>,
}

impl<'p, T: FaerScalar> ShiftInvertHarness<'p, T> {
    fn new(
        a: &'p Csr<T>,
        b: Option<&'p Csr<T>>,
        symmetry: Symmetry,
        definiteness: Definiteness,
    ) -> Result<Self, String> {
        if symmetry == Symmetry::General && !T::IS_COMPLEX {
            return Err("General symmetry needs a complex scalar".into());
        }
        let solver = ShiftedFactorization::new(a, b, definiteness).map_err(|e| format!("{e}"))?;
        let kind = match symmetry {
            Symmetry::Hermitian => Kind::Hermitian,
            Symmetry::General => Kind::General,
        };
        let opts = EpsOptions {
            which: Which::LargestMagnitude,
            ..match kind {
                Kind::Hermitian => EpsOptions::hermitian(1),
                Kind::General => EpsOptions::general(1),
            }
        };
        Ok(Self {
            a,
            b,
            symmetry,
            solver,
            opts,
            theta_convergence: false,
        })
    }

    fn set_thread_policy(&mut self, policy: ThreadPolicy) {
        self.solver.threads = policy;
    }

    fn factor_stats(&self) -> FactorStats {
        self.solver.stats()
    }

    fn solve_near(&mut self, sigma: T, nev: usize) -> Result<TestEigenPairs<T>, String> {
        if self.symmetry == Symmetry::Hermitian && sigma.im() != 0.0 {
            return Err("a Hermitian problem needs a real shift".into());
        }
        self.solver.set_shift(sigma).map_err(|e| format!("{e}"))?;
        let s0 = sigma.to_c64();
        let op = ShiftInvertOperator::new(&self.solver, self.b);
        let weight: Option<&dyn LinearOperator<T>> = match (self.symmetry, self.b) {
            (Symmetry::Hermitian, Some(b)) => Some(b),
            _ => None,
        };
        let original_shift = self.opts.original_shift.or(if self.theta_convergence {
            None
        } else {
            Some(s0)
        });
        let opts = EpsOptions {
            nev,
            original_shift,
            ..self.opts.clone()
        };
        let res = krylov_schur(&op, weight, None, &opts).map_err(|e| format!("{e}"))?;
        let n = self.a.nrows();
        let values: Vec<C64> = res.values.iter().map(|&th| s0 + C64::ONE / th).collect();
        let mut residuals = Vec::with_capacity(values.len());
        let (mut ax, mut bx) = (vec![T::ZERO; n], vec![T::ZERO; n]);
        for (i, &lam) in values.iter().enumerate() {
            let x = res.vectors.col(i);
            self.a.spmv(x, &mut ax);
            match self.b {
                Some(b) => b.spmv(x, &mut bx),
                None => bx.copy_from_slice(x),
            }
            let r2: f64 = ax
                .iter()
                .zip(&bx)
                .map(|(p, q)| (p.to_c64() - lam * q.to_c64()).norm_sqr())
                .sum();
            residuals.push(r2.sqrt() / (lam.norm() * norm2(x)));
        }
        Ok(TestEigenPairs {
            values,
            vectors: res.vectors,
            residuals,
            converged: res.reason == EpsReason::Converged,
            ncv: res.ncv,
            restarts: res.iterations,
            factor_stats: self.solver.stats(),
        })
    }
}

fn fe_spectrum(n: usize) -> Vec<f64> {
    (1..=n)
        .map(|k| {
            let c = (k as f64 * std::f64::consts::PI / (n as f64 + 1.0)).cos();
            6.0 * (1.0 - c) / (2.0 + c)
        })
        .collect()
}

fn nearest(exact: &[f64], sigma: f64, k: usize) -> Vec<f64> {
    let mut v = exact.to_vec();
    v.sort_by(|a, b| (a - sigma).abs().total_cmp(&(b - sigma).abs()));
    v.truncate(k);
    v
}

#[test]
fn interior_shift_real_generalised_uses_lu() {
    let n = 400;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let exact = fe_spectrum(n);
    let mut s =
        ShiftInvertHarness::new(&a, Some(&b), Symmetry::Hermitian, Definiteness::General).unwrap();
    s.opts.tol = 1e-12;
    let sigma = 1.7;
    let r = s.solve_near(sigma, 5).unwrap();
    assert!(r.converged);
    let mut got: Vec<f64> = r.values.iter().take(5).map(|v| v.re).collect();
    let mut want = nearest(&exact, sigma, 5);
    got.sort_by(f64::total_cmp);
    want.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() < 1e-10, "{g} vs {w}");
    }
    assert!(
        r.residuals.iter().take(5).all(|&x| x < 1e-9),
        "{:?}",
        r.residuals
    );
    assert_eq!(r.factor_stats.used, Used::Lu);
}

#[test]
fn shift_below_spectrum_uses_cholesky_and_reuses_the_symbolic_analysis() {
    let n = 300;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let exact = fe_spectrum(n);
    let mut s = ShiftInvertHarness::new(
        &a,
        Some(&b),
        Symmetry::Hermitian,
        Definiteness::PositiveDefinite,
    )
    .unwrap();
    s.opts.tol = 1e-12;
    for (sigma, k) in [(0.0, 4usize), (-0.5, 3), (-2.0, 3)] {
        let r = s.solve_near(sigma, k).unwrap();
        assert!(r.converged);
        for i in 0..k {
            assert!(
                (r.values[i].re - exact[i]).abs() < 1e-10,
                "σ={sigma} {i}: {} vs {}",
                r.values[i].re,
                exact[i]
            );
        }
        assert_eq!(r.factor_stats.used, Used::Cholesky, "σ={sigma}");
    }
    let st = s.factor_stats();
    assert_eq!(st.numeric_count, 3);
    assert_eq!(
        st.symbolic_count, 1,
        "symbolic analysis must be done once for three shifts"
    );
    assert_eq!(st.cholesky_fallbacks, 0);
}

#[test]
fn cholesky_falls_back_to_lu_when_the_shift_enters_the_spectrum() {
    let n = 200;
    let a = laplacian_1d(n);
    let exact = laplacian_1d_eigenvalues(n);
    let mut s = ShiftInvertHarness::new(
        &a,
        None,
        Symmetry::Hermitian,
        Definiteness::PositiveDefinite,
    )
    .unwrap();
    s.opts.tol = 1e-12;
    let r = s.solve_near(1.013, 3).unwrap();
    assert!(r.converged);
    let mut got: Vec<f64> = r.values.iter().map(|v| v.re).collect();
    got.sort_by(f64::total_cmp);
    let mut want = nearest(&exact, 1.013, 3);
    want.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() < 1e-10);
    }
    assert_eq!(r.factor_stats.used, Used::Lu);
    assert_eq!(r.factor_stats.cholesky_fallbacks, 1);
}

#[test]
fn complex_symmetric_general_problem_with_complex_shift() {
    let n = 300;
    let gamma = 0.4;
    let a = Csr::axpby(
        C64::ONE,
        &laplacian_1d(n).to_complex(),
        C64::new(0.0, gamma),
        &Csr::identity(n),
    );
    let exact = laplacian_1d_eigenvalues(n);
    let mut s =
        ShiftInvertHarness::new(&a, None, Symmetry::General, Definiteness::General).unwrap();
    s.opts.tol = 1e-11;
    let sigma = C64::new(1.0, 0.1);
    let r = s.solve_near(sigma, 4).unwrap();
    assert!(r.converged);
    let mut want: Vec<C64> = exact.iter().map(|&e| C64::new(e, gamma)).collect();
    want.sort_by(|a, b| (a - sigma).norm().total_cmp(&(b - sigma).norm()));
    for i in 0..4 {
        assert!(
            (r.values[i] - want[i]).norm() < 1e-9,
            "{i}: {} vs {}",
            r.values[i],
            want[i]
        );
    }
    assert!(r.residuals.iter().all(|&x| x < 1e-8), "{:?}", r.residuals);
}

#[test]
fn complex_hermitian_generalised() {
    let n = 200;
    let ph = C64::new(0.6f64.cos(), 0.6f64.sin());
    let mut t = Vec::new();
    for i in 0..n {
        if i > 0 {
            t.push((i, i - 1, -ph));
        }
        t.push((i, i, C64::new(2.0, 0.0)));
        if i + 1 < n {
            t.push((i, i + 1, -ph.conj()));
        }
    }
    let a = Csr::from_triplets(n, n, &t).unwrap();
    let b = Csr::axpby(
        C64::new(2.0, 0.0),
        &Csr::identity(n),
        C64::ZERO,
        &Csr::identity(n),
    );
    let exact: Vec<f64> = laplacian_1d_eigenvalues(n)
        .iter()
        .map(|e| e / 2.0)
        .collect();
    let mut s =
        ShiftInvertHarness::new(&a, Some(&b), Symmetry::Hermitian, Definiteness::General).unwrap();
    s.opts.tol = 1e-12;
    let r = s.solve_near(C64::new(0.513, 0.0), 4).unwrap();
    assert!(r.converged);
    let mut got: Vec<f64> = r.values.iter().map(|v| v.re).collect();
    got.sort_by(f64::total_cmp);
    let mut want = nearest(&exact, 0.513, 4);
    want.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() < 1e-10, "{g} vs {w}");
    }
    assert!(
        s.solve_near(C64::new(0.513, 0.1), 2).is_err(),
        "Hermitian problems need a real shift"
    );
}

#[test]
fn block_size_two_finds_degenerate_pair_near_the_shift() {
    let (nx, ny) = (20, 20);
    let a = laplacian_2d(nx, ny);
    let exact = laplacian_2d_eigenvalues(nx, ny);
    let mut s =
        ShiftInvertHarness::new(&a, None, Symmetry::Hermitian, Definiteness::General).unwrap();
    s.opts.tol = 1e-11;
    s.opts.block_size = 2;
    let sigma = 3.0;
    let r = s.solve_near(sigma, 4).unwrap();
    assert!(r.converged);
    let mut want = nearest(&exact, sigma, 4);
    want.sort_by(f64::total_cmp);
    let mut got: Vec<f64> = r.values.iter().map(|v| v.re).collect();
    got.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() < 1e-9, "{got:?} vs {want:?}");
    }
}

#[test]
fn solver_solves_shifted_systems_exactly() {
    use femcore::linalg::rng::random_vector;
    let n = 120;
    let (a, b) = (laplacian_1d(n).to_complex(), mass_1d(n, 1.0).to_complex());
    let mut f = ShiftedFactorization::new(&a, Some(&b), Definiteness::General).unwrap();
    for sigma in [C64::new(0.3, 0.2), C64::new(-1.0, 0.0), C64::new(2.5, -0.7)] {
        f.set_shift(sigma).unwrap();
        let x = random_vector::<C64>(n * 3, 5);
        let mut y = x.clone();
        f.solve_block_in_place(&mut y, 3).unwrap();
        let k = Csr::axpby(C64::ONE, &a, -sigma, &b);
        for c in 0..3 {
            let mut ky = vec![C64::ZERO; n];
            k.spmv(&y[c * n..(c + 1) * n], &mut ky);
            let err: f64 = ky
                .iter()
                .zip(&x[c * n..(c + 1) * n])
                .map(|(p, q)| (p - q).norm_sqr())
                .sum::<f64>()
                .sqrt();
            assert!(
                err < 1e-10 * norm(&x[c * n..(c + 1) * n]),
                "σ={sigma}: {err}"
            );
        }
    }
    assert_eq!(f.stats().symbolic_count, 1);
    let _ = <C64 as Scalar>::ONE;
}

#[test]
fn original_problem_convergence_gives_tight_relative_residuals_for_small_eigenvalues() {
    let n = 1000;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let mut s = ShiftInvertHarness::new(
        &a,
        Some(&b),
        Symmetry::Hermitian,
        Definiteness::PositiveDefinite,
    )
    .unwrap();
    s.opts.tol = 1e-8;
    s.opts.ncv = Some(14);
    let tight = s.solve_near(-1e-3, 4).unwrap();
    assert!(tight.converged);
    assert!(
        tight.residuals.iter().take(4).all(|&r| r < 1e-7),
        "{:?}",
        tight.residuals
    );
    s.theta_convergence = true;
    let loose = s.solve_near(-1e-3, 4).unwrap();
    assert!(loose.converged);
    let worst_loose = loose.residuals.iter().take(4).cloned().fold(0.0, f64::max);
    let worst_tight = tight.residuals.iter().take(4).cloned().fold(0.0, f64::max);
    assert!(
        worst_loose > 10.0 * worst_tight,
        "loose {worst_loose:e} tight {worst_tight:e}"
    );
    assert!(loose.restarts <= tight.restarts);
}

#[test]
fn thread_policy_changes_speed_not_results() {
    use femcore::linalg::direct::Threads;
    let n = 3000;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let mut s = ShiftInvertHarness::new(
        &a,
        Some(&b),
        Symmetry::Hermitian,
        Definiteness::PositiveDefinite,
    )
    .unwrap();
    s.opts.tol = 1e-12;
    s.opts.block_size = 3;
    let mut results = Vec::new();
    for solve in [Threads::Sequential, Threads::Global, Threads::Fixed(2)] {
        s.set_thread_policy(ThreadPolicy {
            factor: Threads::Global,
            solve,
        });
        let r = s.solve_near(-1e-3, 4).unwrap();
        assert!(r.converged && r.residuals.iter().take(4).all(|&x| x < 1e-8));
        results.push(r.values.iter().take(4).map(|v| v.re).collect::<Vec<_>>());
    }
    for r in &results[1..] {
        for (a, b) in r.iter().zip(&results[0]) {
            assert!((a - b).abs() < 1e-11 * b.abs().max(1e-3), "{a} vs {b}");
        }
    }
}

#[test]
fn twenty_four_modes_with_a_basis_of_sixty() {
    let n = 3000;
    let exact = fe_spectrum(n);
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let mut s = ShiftInvertHarness::new(
        &a,
        Some(&b),
        Symmetry::Hermitian,
        Definiteness::PositiveDefinite,
    )
    .unwrap();
    s.opts.tol = 1e-11;
    s.opts.ncv = Some(60);
    let sigma = -1e-5;
    let r = s.solve_near(sigma, 24).unwrap();
    assert!(r.converged && r.values.len() >= 24);
    assert!(r.ncv == 60);
    for i in 0..24 {
        let rel = (r.values[i].re - exact[i]).abs() / exact[i];
        assert!(
            rel < 1e-9,
            "mode {i}: {} vs {} (rel {rel:e})",
            r.values[i].re,
            exact[i]
        );
    }
    assert!(
        r.residuals.iter().take(24).all(|&x| x < 1e-9),
        "{:?}",
        r.residuals.iter().take(24).cloned().fold(0.0, f64::max)
    );

    let (n, gamma) = (3000usize, 0.2);
    let a = Csr::axpby(
        C64::ONE,
        &laplacian_1d(n).to_complex(),
        C64::new(0.0, gamma),
        &Csr::identity(n),
    );
    let exact = laplacian_1d_eigenvalues(n);
    let mut s =
        ShiftInvertHarness::new(&a, None, Symmetry::General, Definiteness::General).unwrap();
    s.opts.tol = 1e-11;
    s.opts.ncv = Some(60);
    let sigma = C64::new(0.0, gamma - 1e-4);
    let r = s.solve_near(sigma, 24).unwrap();
    assert!(r.converged && r.values.len() >= 24);
    for i in 0..24 {
        let rel = (r.values[i] - C64::new(exact[i], gamma)).norm() / r.values[i].norm();
        assert!(
            rel < 1e-9,
            "complex mode {i}: {} vs {}",
            r.values[i],
            exact[i]
        );
    }
}

#[test]
fn eigs_sym_positive_shift_below_lambda1_uses_cholesky() {
    use femcore::linalg::driver::{eigs_sym, EigOpts};
    let n = 300;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let exact = fe_spectrum(n);
    let sigma = 0.5 * exact[0];
    assert!(sigma > 0.0 && sigma < exact[0]);

    let opts = EigOpts {
        tol: 1e-12,
        ..EigOpts::default()
    };
    let p = eigs_sym(&a, &b, sigma, 4, &opts, None).unwrap();
    assert!(p.converged);
    for i in 0..4 {
        assert!(
            (p.values[i] - exact[i]).abs() < 1e-9,
            "eigs_sym mode {i}: {} vs {}",
            p.values[i],
            exact[i]
        );
    }

    let mut s = ShiftInvertHarness::new(
        &a,
        Some(&b),
        Symmetry::Hermitian,
        Definiteness::PositiveDefinite,
    )
    .unwrap();
    s.opts.tol = 1e-12;
    let r = s.solve_near(sigma, 4).unwrap();
    assert!(r.converged);
    assert_eq!(r.factor_stats.used, Used::Cholesky);
    assert_eq!(r.factor_stats.cholesky_fallbacks, 0);
    for i in 0..4 {
        assert!(
            (r.values[i].re - exact[i]).abs() < 1e-10,
            "harness mode {i}: {} vs {}",
            r.values[i].re,
            exact[i]
        );
    }
}

#[test]
fn eigs_sym_interior_shift_falls_back_cleanly() {
    use femcore::linalg::driver::{eigs_sym, EigOpts};
    let n = 300;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let exact = fe_spectrum(n);
    let sigma = 1.7;
    assert!(sigma > exact[0]);

    let opts = EigOpts {
        tol: 1e-12,
        ..EigOpts::default()
    };
    let p = eigs_sym(&a, &b, sigma, 5, &opts, None).unwrap();
    assert!(p.converged);
    let mut got = p.values;
    let mut want = nearest(&exact, sigma, 5);
    got.sort_by(f64::total_cmp);
    want.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() < 1e-9, "{g} vs {w}");
    }
}

#[test]
fn eigs_sym_indefinite_uses_general_without_cholesky_attempts() {
    use femcore::linalg::driver::{eigs_sym_indefinite, EigOpts};
    let n = 300;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let exact = fe_spectrum(n);
    let opts = EigOpts {
        tol: 1e-12,
        ..EigOpts::default()
    };
    for sigma in [-0.001, 1.7] {
        let p = eigs_sym_indefinite(&a, &b, sigma, 4, &opts, None).unwrap();
        assert!(
            p.converged,
            "σ={sigma}: restarts={} matvecs={} dim={} values={:?} residuals={:?}",
            p.restarts, p.matvecs, p.dim, p.values, p.residuals
        );
        let mut got = p.values;
        let mut want = nearest(&exact, sigma, 4);
        got.sort_by(f64::total_cmp);
        want.sort_by(f64::total_cmp);
        for (g, w) in got.iter().zip(&want) {
            assert!((g - w).abs() < 1e-9, "σ={sigma}: {g} vs {w}");
        }

        let mut s =
            ShiftInvertHarness::new(&a, Some(&b), Symmetry::Hermitian, Definiteness::General)
                .unwrap();
        s.opts.tol = 1e-12;
        let r = s.solve_near(sigma, 4).unwrap();
        assert!(r.converged);
        assert_eq!(r.factor_stats.used, Used::Lu, "σ={sigma}");
        assert_eq!(r.factor_stats.cholesky_fallbacks, 0, "σ={sigma}");
    }
}

#[test]
fn cholesky_failure_sigma_skips_higher_shifts_but_allows_lower_pd_shift() {
    let n = 200;
    let a = laplacian_1d(n);
    let b = mass_1d(n, 1.0);
    let exact = fe_spectrum(n);
    let s_indef = 1.0;
    let s_higher = 1.5;
    let s_pd = 0.5 * exact[0];
    assert!(s_pd > 0.0 && s_pd < exact[0] && s_indef > exact[0] && s_higher >= s_indef);

    let mut f = ShiftedFactorization::new(&a, Some(&b), Definiteness::PositiveDefinite).unwrap();
    f.set_shift(s_indef).unwrap();
    assert_eq!(f.stats().used, Used::Lu);
    assert_eq!(f.stats().cholesky_fallbacks, 1);

    f.set_shift(s_higher).unwrap();
    assert_eq!(f.stats().used, Used::Lu);
    assert_eq!(
        f.stats().cholesky_fallbacks,
        1,
        "shift >= failed sigma must skip try_cholesky"
    );

    f.set_shift(s_indef).unwrap();
    assert_eq!(f.stats().used, Used::Lu);
    assert_eq!(
        f.stats().cholesky_fallbacks,
        1,
        "shift == failed sigma must skip try_cholesky"
    );

    f.set_shift(s_pd).unwrap();
    assert_eq!(f.stats().used, Used::Cholesky);
    assert_eq!(f.stats().cholesky_fallbacks, 1);

    // Replacing matrices resets the remembered failed shift.
    f.replace_matrices(&a, Some(&b)).unwrap();
    f.set_shift(s_higher).unwrap();
    assert_eq!(f.stats().used, Used::Lu);
    assert_eq!(f.stats().cholesky_fallbacks, 2);
}
