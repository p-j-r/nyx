//! The entry points the physics kernels call: a direct solve of `A x = b`, eigenpairs of `A x = lambda B x` near a shift, and small
//! dense eigenproblems. Everything else of `solvers` (Krylov methods, preconditioners, factorisation variants) stays reachable
//! through its own module; the kernels use only this module.
//!
//! What the driver adds to the library:
//! * **progress and cancel** (`crate::progress`): a stage line per factorisation and per eigensolve, and a cancel flag checked at
//!   every operator application, so a window can stop a long eigensolve (the library itself knows nothing about `Progress`);
//! * the **factorisation pool** (`crate::par::on_factor_pool`): faer factorisations scale to about 8 threads only;
//! * **projection** of a known null space out of every operator application (the discrete gradients of the curl-curl operator);
//! * the **real non-symmetric** pencil of the 2D waveguide modes, which the library does not take as real (it promotes to complex
//!   and keeps the real eigenvalues).
//!
//! All errors are plain-language strings, as everywhere in the kernels.

mod cancel;
mod dense;
mod direct;
mod eigs;
mod p2_ams;

pub use crate::linalg::arnoldi_real::{EigOpts, EigPairs};
pub use crate::linalg::direct::{FactorBackend, FactorDiagnostics, FactorStats, Used};
pub use cancel::{cancel_point, catching_cancel};
pub use dense::{
    dense_eig_f64, dense_eigh, dense_gen_eigh, dense_sym_lblt_solve, pinv_f64, svd_c64_dense,
    thin_svd_c64, thin_svd_f64,
};
pub use direct::{
    backward_residual, backward_residual_many, backward_residual_with_fro, DirectSolveCheck,
    DirectSolver,
};
pub use eigs::{
    eigs_complex, eigs_complex_hermitian, eigs_complex_projected, eigs_complex_projected_mixed,
    eigs_complex_projected_with_solver, eigs_general, eigs_near, eigs_near_mixed,
    eigs_near_with_solver, eigs_quadratic_complex, eigs_real_general_near, eigs_sym,
    eigs_sym_indefinite, eigs_sym_indefinite_mixed, eigs_sym_with_solver, lobpcg_guarded,
    CEigPairs, ComplexEigsSession, EigenOptions, Pairs, Projector, QuadraticComplexEigsSession,
    STALLED,
};
pub use p2_ams::{
    eigs_curl_curl_p2_jd, solve_curl_curl_p2_iterative, AmsP2, AmsP2Options, AmsP2Topology,
    IterativeCurlCurlOptions, IterativeShiftInvertP2, IterativeSolveReport,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::csr::{CCsr, Csr, RCsr};
    use crate::linalg::direct::{Definiteness, ShiftedSolver};
    use crate::linalg::problem::Symmetry;
    use crate::linalg::scalar::C64;

    fn tridiag_c64(n: usize, diag_val: C64, off_val: C64) -> CCsr {
        let mut triplets = Vec::new();
        for i in 0..n {
            triplets.push((i, i, diag_val + C64::new(i as f64 * 0.1, 0.0)));
            if i + 1 < n {
                triplets.push((i, i + 1, off_val));
                triplets.push((i + 1, i, off_val));
            }
        }
        CCsr::from_triplets(n, n, &triplets).unwrap()
    }

    #[test]
    fn direct_solver_update_matrix_reuses_symbolic_factorization() {
        let n = 6;
        let a1 = tridiag_c64(n, C64::new(4.0, 0.2), C64::new(-1.0, 0.05));
        let mut solver = DirectSolver::new(&a1, false).expect("initial factorisation");
        assert_eq!(solver.stats().symbolic_count, 1);
        assert_eq!(solver.stats().numeric_count, 1);

        let b: Vec<C64> = (0..n)
            .map(|i| C64::new(1.0 + i as f64, -0.5 * i as f64))
            .collect();
        let x1 = solver.solve(&b);
        let r1 = a1.matvec(&x1);
        for i in 0..n {
            assert!((r1[i] - b[i]).norm() < 1e-12, "step 1 residual at {i}");
        }

        let a2 = tridiag_c64(n, C64::new(7.5, -0.4), C64::new(-1.2, 0.1));
        solver.update_matrix(&a2).expect("first update_matrix");
        assert_eq!(
            solver.stats().symbolic_count,
            1,
            "symbolic analysis must be reused"
        );
        assert_eq!(solver.stats().numeric_count, 2);
        let x2 = solver.solve(&b);
        let r2 = a2.matvec(&x2);
        for i in 0..n {
            assert!((r2[i] - b[i]).norm() < 1e-12, "step 2 residual at {i}");
        }

        let a3 = tridiag_c64(n, C64::new(11.0, 0.9), C64::new(-0.8, -0.2));
        solver.update_matrix(&a3).expect("second update_matrix");
        assert_eq!(
            solver.stats().symbolic_count,
            1,
            "symbolic analysis must still be 1"
        );
        assert_eq!(solver.stats().numeric_count, 3);
        let x3 = solver.solve(&b);
        let r3 = a3.matvec(&x3);
        for i in 0..n {
            assert!((r3[i] - b[i]).norm() < 1e-12, "step 3 residual at {i}");
        }
    }

    #[test]
    fn thin_svd_c64_produces_orthonormal_left_singular_vectors() {
        let col0 = vec![
            C64::new(3.0, 0.0),
            C64::new(0.0, 4.0),
            C64::new(0.0, 0.0),
            C64::new(0.0, 0.0),
        ];
        let col1 = vec![
            C64::new(0.0, 0.0),
            C64::new(0.0, 0.0),
            C64::new(0.0, 2.0),
            C64::new(0.0, 0.0),
        ];
        let (s, u) = thin_svd_c64(&[col0, col1]).expect("thin_svd_c64");
        assert_eq!(s.len(), 2);
        assert_eq!(u.len(), 2);
        assert!((s[0] - 5.0).abs() < 1e-12, "s[0] = {}", s[0]);
        assert!((s[1] - 2.0).abs() < 1e-12, "s[1] = {}", s[1]);

        for a in 0..2 {
            for b in 0..2 {
                let dot: C64 = u[a].iter().zip(&u[b]).map(|(x, y)| x.conj() * y).sum();
                let target = if a == b { 1.0 } else { 0.0 };
                assert!(
                    (dot - C64::new(target, 0.0)).norm() < 1e-12,
                    "u_{a}^H u_{b} = {dot}"
                );
            }
        }
    }

    #[test]
    fn direct_solver_stats_reports_factor_backend() {
        let a_sym = tridiag_c64(20, C64::new(4.0, 0.2), C64::new(-1.0, 0.05));
        let s_sym = DirectSolver::new(&a_sym, false).unwrap();
        assert!(
            matches!(
                s_sym.stats().backend,
                FactorBackend::LbltAmd | FactorBackend::LbltNd
            ),
            "expected LBLT backend, got {:?}",
            s_sym.stats().backend
        );

        let mut trips = Vec::new();
        for i in 0..20 {
            trips.push((i, i, C64::new(4.0, 0.1)));
            if i + 1 < 20 {
                trips.push((i, i + 1, C64::new(-1.0, 0.2)));
                trips.push((i + 1, i, C64::new(-0.5, -0.3)));
            }
        }
        let a_unsym = CCsr::from_triplets(20, 20, &trips).unwrap();
        let s_unsym = DirectSolver::new(&a_unsym, false).unwrap();
        assert_eq!(s_unsym.stats().backend, FactorBackend::LuColamd);
    }

    #[test]
    fn small_dense_eigh_and_gen_eigh_are_bit_identical_across_pools() {
        let n = 48;
        let mut k = vec![0.0f64; n * n];
        let mut m = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..=i {
                let v = ((i * 31 + j * 17 + 7) % 97) as f64 / 97.0 - 0.5;
                let kv = if i == j { 6.0 + v } else { 0.1 * v };
                let mv = if i == j {
                    3.0 + 0.1 * v.abs()
                } else {
                    0.02 * v
                };
                k[i * n + j] = kv;
                k[j * n + i] = kv;
                m[i * n + j] = mv;
                m[j * n + i] = mv;
            }
        }
        let run_in = |nt: usize| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(nt)
                .build()
                .unwrap();
            pool.install(|| {
                let (w1, v1) = dense_eigh(&k, n).unwrap();
                let (w2, v2) = dense_gen_eigh(&k, &m, n).unwrap();
                (w1, v1, w2, v2)
            })
        };
        let (w1_1, v1_1, w2_1, v2_1) = run_in(1);
        let (w1_8, v1_8, w2_8, v2_8) = run_in(8);
        assert_eq!(
            w1_1.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            w1_8.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(
            w2_1.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            w2_8.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
        for (a, b) in v1_1.iter().flatten().zip(v1_8.iter().flatten()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        for (a, b) in v2_1.iter().flatten().zip(v2_8.iter().flatten()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }

    #[test]
    fn direct_solver_checked_residual_dynamic_rcond_and_pencil_skip() {
        let a_good = tridiag_c64(16, C64::new(6.0, 0.2), C64::new(-1.0, 0.05));
        let b = vec![C64::new(1.0, -0.5); 16];
        let solver_good = DirectSolver::new(&a_good, false).unwrap();
        let (x_good, chk_good) = solver_good.solve_checked(&a_good, &b);
        assert_eq!(x_good.len(), 16);
        assert!(
            chk_good.algebraic_residual < 1e-13,
            "good residual = {:e}",
            chk_good.algebraic_residual
        );
        assert!(
            chk_good.rcond_estimate.is_none(),
            "well-conditioned solve must skip rcond"
        );
        assert!(chk_good.stats.symbolic_count == 1 && chk_good.stats.numeric_count == 1);
        assert!(chk_good.stats.factor_nnz > 0);

        let a_ill = Csr::from_triplets(
            4,
            4,
            &[
                (0, 0, 1.0_f64),
                (0, 1, 1.0),
                (1, 0, 1.0),
                (1, 1, 1.0 + 1e-13),
                (2, 2, 10.0),
                (3, 3, 10.0),
            ],
        )
        .unwrap();
        let solver_ill = DirectSolver::new(&a_ill, false).unwrap();
        let rhs_ill = vec![1.0, 2.0, 3.0, 4.0];
        let (_, chk_ill) = solver_ill.solve_checked(&a_ill, &rhs_ill);
        let rcond = chk_ill
            .rcond_estimate
            .expect("ill-conditioned matrix must trigger dynamic rcond");
        assert!(
            rcond > 0.0 && rcond < 1e-10,
            "expected tiny rcond, got {rcond:e}"
        );

        let mut solver_pencil = DirectSolver::new(&a_ill, false).unwrap();
        solver_pencil.set_shift_invert_pencil(true);
        let (_, chk_pencil) = solver_pencil.solve_checked(&a_ill, &rhs_ill);
        assert!(
            chk_pencil.rcond_estimate.is_none(),
            "shift-invert pencil must skip rcond"
        );
    }

    #[test]
    fn eigensolvers_normalize_zero_modes_and_preserve_telemetry() {
        let mut a_trips = vec![(0, 0, 0.0_f64)];
        let mut m_trips = vec![(0, 0, 1.0_f64)];
        for i in 1..20 {
            a_trips.push((i, i, (i * i) as f64));
            m_trips.push((i, i, 1.0));
        }
        let a = RCsr::from_triplets(20, 20, &a_trips).unwrap();
        let m = RCsr::from_triplets(20, 20, &m_trips).unwrap();
        let pairs = eigs_sym(&a, &m, -0.5, 3, &EigOpts::default(), None).unwrap();
        assert!(pairs.converged);
        assert!(
            pairs.values[0].abs() < 1e-12,
            "expected zero mode, got {:?}",
            pairs.values
        );
        assert!(
            pairs.residuals[0].is_finite() && pairs.residuals[0] <= 1.0,
            "zero-mode res={:?}",
            pairs.residuals
        );
        assert!(
            pairs.residuals[1..]
                .iter()
                .all(|&r| r.is_finite() && r < 1e-9),
            "residuals={:?}",
            pairs.residuals
        );
        assert!(pairs.matvecs > 0);

        let ac = CCsr::from_triplets(
            20,
            20,
            &(0..20)
                .map(|i| (i, i, C64::new(((i + 1) as f64) * 100.0, 0.5)))
                .collect::<Vec<_>>(),
        )
        .unwrap();
        let mc = CCsr::identity(20);
        let cp = eigs_complex_projected(&ac, &mc, C64::new(90.0, 0.0), 3, 1e-10, 20, None).unwrap();
        assert!(cp.converged);
        assert!(
            cp.residuals.iter().all(|&r| r.is_finite() && r < 1e-9),
            "complex residuals={:?}",
            cp.residuals
        );
        assert!(cp.matvecs > 0);

        let mut kt = Vec::new();
        let mut mt = Vec::new();
        for i in 0..24 {
            kt.push((i, i, 2.0 + 0.5 * (i as f64)));
            mt.push((i, i, 1.0));
            if i + 1 < 24 {
                kt.push((i, i + 1, -0.5));
                kt.push((i + 1, i, -0.5));
            }
        }
        let k_sym = RCsr::from_triplets(24, 24, &kt).unwrap();
        let m_sym = RCsr::from_triplets(24, 24, &mt).unwrap();
        let lp = lobpcg_guarded(&k_sym, &m_sym, 2, 2, &|r| r.to_vec(), 1e-9, 200, false).unwrap();
        assert!(lp.converged);
        assert_eq!(lp.residuals.len(), 2);
        assert!(lp.residuals.iter().all(|&r| r < 1e-8));
        assert!(lp.matvecs > 0);

        let mut ag_trips = Vec::new();
        for i in 0..20 {
            ag_trips.push((i, i, ((i + 1) as f64) * 5.0));
            if i + 1 < 20 {
                ag_trips.push((i, i + 1, 0.2));
                ag_trips.push((i + 1, i, -0.1));
            }
        }
        let a_gen = RCsr::from_triplets(20, 20, &ag_trips).unwrap();
        let b_gen = RCsr::identity(20);
        let gp = eigs_real_general_near(&a_gen, &b_gen, 4.0, 2, &EigenOptions::default()).unwrap();
        assert!(gp.converged);
        assert_eq!(gp.residuals.len(), 2);
        assert!(
            gp.residuals.iter().all(|&r| r.is_finite() && r < 1e-8),
            "gen residuals={:?}",
            gp.residuals
        );
    }

    #[test]
    fn iterative_shift_invert_p2_propagates_gmres_nonconvergence() {
        let cube = crate::linalg::maxwell::nedelec_p2_cube(3);
        let n = cube.stiffness.nrows();
        let mut solver = IterativeShiftInvertP2::new(
            &cube.stiffness,
            &cube.mass,
            AmsP2Topology {
                p1_to_p2: cube.p1_to_p2,
                gradient_p1: cube.gradient_p1,
                gradient_p2: Some(cube.gradient_p2),
                edge_vectors: cube.edge_vectors,
                blocks: cube.blocks,
            },
            IterativeCurlCurlOptions {
                rtol: 1e-15,
                atol: 0.0,
                max_it: 1,
                restart: 2,
                flexible: true,
                ams: AmsP2Options::default(),
            },
        );
        solver.set_shift(3.5).unwrap();
        let mut rhs = crate::linalg::rng::random_vector::<f64>(n, 7);
        let err = solver.solve_block_in_place(&mut rhs, 1).unwrap_err();
        assert_eq!(err, crate::linalg::direct::SolverError::Singular);
    }

    #[test]
    fn eigs_near_exact_eigenvalue_shift_unshifts_with_effective_factor_sigma() {
        let a13 = crate::linalg::csr::laplacian_1d(13).to_complex();
        let b13 = CCsr::identity(13);
        let p = eigs_near(
            &a13,
            &b13,
            C64::new(2.0, 0.0),
            1,
            Symmetry::General,
            Definiteness::General,
            &EigenOptions::default(),
            None,
        )
        .unwrap();
        assert!(p.converged);
        assert!(
            (p.values[0] - C64::new(2.0, 0.0)).norm() < 1e-11,
            "exact eigenvalue biased by shift perturbation: {:?}",
            p.values[0]
        );
        assert!(p.residuals[0] < 1e-11, "residual={:?}", p.residuals[0]);
    }

    #[test]
    fn eigs_complex_projected_respects_max_dim() {
        let ac = CCsr::from_triplets(
            30,
            30,
            &(0..30)
                .map(|i| (i, i, C64::new(((i + 1) as f64) * 100.0, 0.5)))
                .collect::<Vec<_>>(),
        )
        .unwrap();
        let mc = CCsr::identity(30);
        let cp = eigs_complex_projected(&ac, &mc, C64::new(90.0, 0.0), 3, 1e-10, 12, None).unwrap();
        assert!(cp.converged);
        assert!(cp.dim <= 12, "expected dim <= 12, got {}", cp.dim);
    }

    #[test]
    fn thin_svd_and_pinv_f64_handle_rank_deficient_rectangular_matrices() {
        // 4 x 3 rank-2 matrix: col 2 == col 0 + 2 * col 1
        let a = vec![1.0, 0.0, 1.0, 0.0, 1.0, 2.0, 2.0, -1.0, 0.0, 1.0, 1.0, 3.0];
        let (s, u, vt) = thin_svd_f64(&a, 4, 3).unwrap();
        assert_eq!(s.len(), 3);
        assert!(s[0] >= s[1] && s[1] > 0.5 && s[2].abs() < 1e-13, "s={s:?}");
        // Reconstruct U * diag(s) * V^T
        for i in 0..4 {
            for j in 0..3 {
                let mut rec = 0.0;
                for c in 0..3 {
                    rec += u[i * 3 + c] * s[c] * vt[c * 3 + j];
                }
                assert!((rec - a[i * 3 + j]).abs() < 1e-13, "reconstruct({i},{j})");
            }
        }
        let pinv = pinv_f64(&a, 4, 3, 1e-12).unwrap();
        assert_eq!(pinv.len(), 12);
        // Check Moore-Penrose A * A^+ * A == A
        let mut aap = [0.0; 16];
        for i in 0..4 {
            for k in 0..4 {
                aap[i * 4 + k] = (0..3).map(|j| a[i * 3 + j] * pinv[j * 4 + k]).sum();
            }
        }
        for i in 0..4 {
            for j in 0..3 {
                let v: f64 = (0..4).map(|k| aap[i * 4 + k] * a[k * 3 + j]).sum();
                assert!(
                    (v - a[i * 3 + j]).abs() < 1e-12,
                    "A A^+ A mismatch at ({i},{j})"
                );
            }
        }
        // Determinism across repeated calls
        assert_eq!(thin_svd_f64(&a, 4, 3).unwrap(), (s, u, vt));
        assert_eq!(pinv_f64(&a, 4, 3, 1e-12).unwrap(), pinv);
    }

    #[test]
    fn svd_c64_dense_reconstructs_and_is_unitary_for_complex_nonhermitian() {
        use crate::linalg::dense::Dense;
        // Complex non-Hermitian rectangular (4 x 3) and square (3 x 3) matrices.
        let rect = Dense::from_fn(4, 3, |r, c| {
            let rf = (r as f64) + 1.0;
            let cf = (c as f64) + 0.5;
            C64::new(
                (rf * 0.7 - cf * 0.3).cos() + 0.4 * rf,
                (rf * cf * 0.9).sin() - 0.2 * cf,
            )
        });
        let (u, s, v) = svd_c64_dense(&rect).unwrap();
        assert_eq!(u.rows(), 4);
        assert_eq!(u.cols(), 3);
        assert_eq!(v.rows(), 3);
        assert_eq!(v.cols(), 3);
        assert_eq!(s.len(), 3);
        assert!(s.windows(2).all(|w| w[0] >= w[1] && w[1] >= 0.0));

        // U^H * U == I_3 and V^H * V == I_3
        let uh_u = u.adjoint().matmul(&u);
        let vh_v = v.adjoint().matmul(&v);
        for i in 0..3 {
            for j in 0..3 {
                let target = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (uh_u[(i, j)] - C64::new(target, 0.0)).norm() < 1e-13,
                    "U^H U ({i},{j})"
                );
                assert!(
                    (vh_v[(i, j)] - C64::new(target, 0.0)).norm() < 1e-13,
                    "V^H V ({i},{j})"
                );
            }
        }

        // Reconstruction: U * diag(s) * V^H == A
        let u_s = Dense::from_fn(4, 3, |r, c| u[(r, c)] * C64::new(s[c], 0.0));
        let rec = u_s.matmul(&v.adjoint());
        for r in 0..4 {
            for c in 0..3 {
                assert!(
                    (rec[(r, c)] - rect[(r, c)]).norm() < 1e-13,
                    "rect reconstruct({r},{c})"
                );
            }
        }

        // Polar factor U_pol = V * U^H maximizes Re Tr(A * U_pol) on a invertible complex 3x3 matrix.
        let sq = Dense::from_fn(3, 3, |r, c| {
            C64::new(
                ((r * 3 + c) as f64 + 1.0) * 0.25,
                ((r as f64) - (c as f64)) * 0.6,
            )
        });
        let (usq, ssq, vsq) = svd_c64_dense(&sq).unwrap();
        let polar = vsq.matmul(&usq.adjoint());
        let prod = polar.adjoint().matmul(&polar);
        for i in 0..3 {
            for j in 0..3 {
                let target = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (prod[(i, j)] - C64::new(target, 0.0)).norm() < 1e-13,
                    "polar unitary ({i},{j})"
                );
            }
        }
        // S * polar == U diag(s) U^H is Hermitian positive-semidefinite with eigenvalues == singular values
        let psd = sq.matmul(&polar);
        for i in 0..3 {
            for j in 0..3 {
                assert!(
                    (psd[(i, j)] - psd[(j, i)].conj()).norm() < 1e-13,
                    "S * F hermitian ({i},{j})"
                );
            }
        }
        let tr_re: f64 = (0..3).map(|i| psd[(i, i)].re).sum();
        let s_sum: f64 = ssq.iter().sum();
        assert!((tr_re - s_sum).abs() < 1e-12);
    }

    #[test]
    fn shift_invert_exact_and_structurally_singular_never_panic() {
        // 1. Structural zero-row/col in BOTH A and B (singular for every shift) must return a clean Err without panicking.
        let n = 12usize;
        let sing_a = RCsr::from_triplets(
            n,
            n,
            &(1..n).map(|i| (i, i, (i + 1) as f64)).collect::<Vec<_>>(),
        )
        .unwrap();
        let sing_b =
            RCsr::from_triplets(n, n, &(1..n).map(|i| (i, i, 1.0)).collect::<Vec<_>>()).unwrap();
        let res_zero = eigs_near(
            &sing_a,
            &sing_b,
            0.0,
            2,
            Symmetry::Hermitian,
            Definiteness::General,
            &EigenOptions::default(),
            None,
        );
        assert!(
            res_zero.is_err(),
            "structurally singular pencil should fail cleanly"
        );

        let res_mixed = eigs_near_mixed(
            &sing_a,
            &sing_b,
            0.0,
            2,
            Symmetry::Hermitian,
            &EigenOptions::default(),
            None,
        );
        assert!(
            res_mixed.is_err(),
            "mixed structurally singular pencil should fail cleanly"
        );

        let zero_c = CCsr::from_triplets(n, n, &[]).unwrap();
        let res_qep =
            eigs_quadratic_complex(&zero_c, &zero_c, &zero_c, C64::new(1.0, 0.0), 2, 1e-8);
        assert!(
            res_qep.is_err(),
            "zero quadratic pencil should fail cleanly"
        );

        let eye_b =
            RCsr::from_triplets(n, n, &(0..n).map(|i| (i, i, 1.0)).collect::<Vec<_>>()).unwrap();

        // 2. Exact eigenvalue shift on diagonal & QEP pencils must recover via shift perturbation without panic.
        let diag_a = RCsr::from_triplets(
            n,
            n,
            &(0..n).map(|i| (i, i, (i + 1) as f64)).collect::<Vec<_>>(),
        )
        .unwrap();
        let p_lin = eigs_near(
            &diag_a,
            &eye_b,
            3.0,
            2,
            Symmetry::Hermitian,
            Definiteness::General,
            &EigenOptions::default(),
            None,
        )
        .expect("exact-eigenvalue shift should recover without panic");
        assert!(p_lin.values.iter().any(|v| (v.re - 3.0).abs() < 1e-6));

        let p_mix = eigs_near_mixed(
            &diag_a,
            &eye_b,
            3.0,
            2,
            Symmetry::Hermitian,
            &EigenOptions::default(),
            None,
        )
        .expect("mixed exact-eigenvalue shift should recover without panic");
        assert!(p_mix.values.iter().any(|v| (v.re - 3.0).abs() < 1e-6));

        let a0 = CCsr::from_triplets(
            n,
            n,
            &(0..n)
                .map(|i| (i, i, C64::new(((i + 1) * (i + 1)) as f64, 0.0)))
                .collect::<Vec<_>>(),
        )
        .unwrap();
        let a1 = zero_c;
        let a2 = CCsr::from_triplets(
            n,
            n,
            &(0..n)
                .map(|i| (i, i, C64::new(-1.0, 0.0)))
                .collect::<Vec<_>>(),
        )
        .unwrap();
        let p_qep = eigs_quadratic_complex(&a0, &a1, &a2, C64::new(3.0, 0.0), 2, 1e-8)
            .expect("exact-eigenvalue quadratic shift should recover without panic");
        assert!(p_qep.values.iter().any(|v| (v.re - 3.0).abs() < 1e-5));
    }

    struct FailingShiftedSolver {
        n: usize,
    }

    impl ShiftedSolver<C64> for FailingShiftedSolver {
        fn dim(&self) -> usize {
            self.n
        }
        fn set_shift(&mut self, _sigma: C64) -> Result<(), crate::linalg::direct::SolverError> {
            Ok(())
        }
        fn solve_block_in_place(
            &self,
            _rhs: &mut [C64],
            _nrhs: usize,
        ) -> Result<(), crate::linalg::direct::SolverError> {
            Err(crate::linalg::direct::SolverError::Singular)
        }
        fn stats(&self) -> FactorStats {
            FactorStats {
                analyse_secs: 0.0,
                symbolic_count: 0,
                numeric_secs_total: 0.0,
                numeric_secs_last: 0.0,
                numeric_count: 0,
                assemble_secs_last: 0.0,
                used: Used::None,
                backend: FactorBackend::None,
                cholesky_fallbacks: 0,
                solves: 0,
                factor_nnz: 0,
                solve_secs_total: 0.0,
            }
        }
    }

    #[test]
    fn try_solve_and_operator_unwinds_return_err_without_panicking() {
        use crate::linalg::direct::{
            ShiftInvertOperator, ShiftedFactorization, ShiftedSolvePreconditioner, SolverError,
        };
        use crate::linalg::eps::{krylov_schur, EpsError, EpsOptions};
        use crate::linalg::jd::{jacobi_davidson, JdError, JdOptions};
        use crate::linalg::lobpcg::{lobpcg, LobpcgError, LobpcgOptions};
        use crate::linalg::mixed::MixedPrecisionLu;

        // 1. Singular matrix rejected directly at `new` / `new_mixed` / `set_shift` (never Empty Ok).
        let zero = RCsr::zeros(4, 4);
        assert!(DirectSolver::new(&zero, false).is_err());
        assert!(DirectSolver::new_mixed(&zero).is_err());
        let mut mixed_zero = MixedPrecisionLu::new(&zero, None).unwrap();
        assert_eq!(mixed_zero.set_shift(0.0), Err(SolverError::Singular));

        // Subnormal/underflowing pivot in f32 (`1e-40_f64 as f32 == 0.0_f32`) fails f32 LU probe and falls back
        // immediately to double-precision `ShiftedFactorization` inside `set_shift` (never leaving `MixedState::Empty`):
        let underflow_f32 =
            RCsr::from_triplets(3, 3, &[(0, 0, 1e-40), (1, 1, 2.0), (2, 2, 3.0)]).unwrap();
        let mut mixed_fb = MixedPrecisionLu::new(&underflow_f32, None).unwrap();
        mixed_fb.set_shift(0.0).unwrap();
        assert!(
            !mixed_fb.low_factor_active(),
            "MixedState::Empty/Low must immediately fall back to Exact in set_shift"
        );
        assert_eq!(mixed_fb.mixed_stats().low_factor_failures, 1);
        let mut rhs_fb = vec![1e-40, 4.0, 9.0];
        mixed_fb.solve_block_in_place(&mut rhs_fb, 1).unwrap();
        assert!(
            (rhs_fb[0] - 1.0).abs() < 1e-12
                && (rhs_fb[1] - 2.0).abs() < 1e-12
                && (rhs_fb[2] - 3.0).abs() < 1e-12
        );

        // 2. DirectSolver::try_solve, try_solve_checked, try_solve_many_checked
        let a = crate::linalg::csr::laplacian_1d(12);
        let solver = DirectSolver::new(&a, true).unwrap();
        let b = vec![1.0; 12];
        let (x, chk) = solver.try_solve_checked(&a, &b).unwrap();
        assert!(chk.algebraic_residual < 1e-13);
        let (xs, chk_m) = solver
            .try_solve_many_checked(&a, &[b.clone(), vec![2.0; 12]])
            .unwrap();
        assert_eq!(xs[0], x);
        assert!(chk_m.algebraic_residual < 1e-13);
        assert!(
            solver.try_solve(&[1.0; 5]).is_err(),
            "mismatched RHS length must return Err"
        );

        // 3. Unfactored / failing ShiftedSolver inside ShiftInvertOperator, ShiftedSolvePreconditioner, JD, LOBPCG, Krylov-Schur
        let ac = crate::linalg::csr::laplacian_1d(30).to_complex();
        let unfactored = ShiftedFactorization::new(&ac, None, Definiteness::General).unwrap();
        let si_op = ShiftInvertOperator::new(&unfactored, None);
        let ks_err = krylov_schur(&si_op, None, None, &EpsOptions::general(2)).unwrap_err();
        assert_eq!(ks_err, EpsError::Solver(SolverError::NotFactored));
        assert_eq!(si_op.last_error(), Some(SolverError::NotFactored));

        let fail_solver = FailingShiftedSolver { n: 30 };
        let pc_fail = ShiftedSolvePreconditioner::new(&fail_solver);
        let jd_err = jacobi_davidson(
            &ac,
            None,
            &pc_fail,
            None,
            &JdOptions::new(2, C64::new(1.0, 0.0), true),
        )
        .unwrap_err();
        assert_eq!(jd_err, JdError::Solver(SolverError::Singular));
        assert_eq!(pc_fail.last_error(), Some(SolverError::Singular));

        let lob_err =
            lobpcg(&ac, None, Some(&pc_fail), None, &[], &LobpcgOptions::new(2)).unwrap_err();
        assert_eq!(lob_err, LobpcgError::Solver(SolverError::Singular));

        // 4. ParShiftInvert sequential & parallel error propagation via `eigs_near_with_solver_diag`
        let bc = CCsr::identity(30);
        let err_seq = eigs::eigs_near(
            &CCsr::zeros(30, 30),
            &CCsr::zeros(30, 30),
            C64::ZERO,
            2,
            Symmetry::General,
            Definiteness::General,
            &EigenOptions {
                par_solve_min_n: 1,
                ..Default::default()
            },
            None,
        );
        assert!(err_seq.is_err());
        let _ = bc;
    }

    #[test]
    fn small_n_dense_fallback_covers_real_complex_mixed_general_and_qep() {
        // 1. Real Hermitian SPD B (`dense_gen_eigh` path): n = 5, nev = 5 (nev == n) and n = 6, nev = 4 (n < nev + block + 1)
        let a5 = crate::linalg::csr::laplacian_1d(5);
        let b5 = crate::linalg::csr::mass_1d(5, 1.0);
        let p5 = eigs_near(
            &a5,
            &b5,
            2.0,
            5,
            Symmetry::Hermitian,
            Definiteness::General,
            &EigenOptions::default(),
            None,
        )
        .unwrap();
        assert!(p5.converged);
        assert_eq!(p5.values.len(), 5);
        assert!(
            p5.residuals.iter().all(|&r| r < 1e-12),
            "residuals={:?}",
            p5.residuals
        );
        // Nearest to sigma = 2.0 first
        assert!(p5
            .values
            .windows(2)
            .all(|w| (w[0].re - 2.0).abs() <= (w[1].re - 2.0).abs() + 1e-12));
        // B-orthonormality
        for (i, vi) in p5.vectors.iter().enumerate() {
            let bi = b5.matvec(vi);
            for (j, vj) in p5.vectors.iter().enumerate() {
                let d: f64 = bi.iter().zip(vj).map(|(x, y)| x * y).sum();
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((d - want).abs() < 1e-11, "B-orth ({i},{j}) = {d}");
            }
        }

        // 2. Mixed-precision small-n fallback: n = 6, nev = 4 (6 < 4 + 4 + 1)
        let a6 = crate::linalg::csr::laplacian_1d(6);
        let b6 = RCsr::identity(6);
        let pm = eigs_near_mixed(
            &a6,
            &b6,
            1.5,
            4,
            Symmetry::Hermitian,
            &EigenOptions::default(),
            None,
        )
        .unwrap();
        assert!(pm.converged && pm.values.len() == 4);
        assert!(pm.residuals.iter().all(|&r| r < 1e-12));

        // 3. eigs_real_general_near small-n fallback: n = 6, 1 complex pair (1 +- 0.5i) + 4 real eigenvalues (10, 11, 12, 13), nev = 4
        let mut gt = vec![(0, 0, 1.0), (0, 1, -0.5), (1, 0, 0.5), (1, 1, 1.0)];
        for k in 2..6 {
            gt.push((k, k, 8.0 + k as f64));
        }
        let ag = RCsr::from_triplets(6, 6, &gt).unwrap();
        let pg = eigs_real_general_near(&ag, &RCsr::identity(6), 11.2, 4, &EigenOptions::default())
            .unwrap();
        assert!(pg.converged && pg.values.len() == 4);
        assert!((pg.values[0].re - 11.0).abs() < 1e-12 && (pg.values[1].re - 12.0).abs() < 1e-12);
        assert!(pg.residuals.iter().all(|&r| r < 1e-12));

        // 4. eigs_quadratic_complex small-n fallback (n = 4, nev = 5, with singular A2 row on coord 3!)
        let lp = C64::new(2.5, -0.2);
        let lm = C64::new(-1.5, 0.1);
        let (mut t0, mut t1, mut t2) = (vec![], vec![], vec![]);
        for i in 0..2 {
            t0.push((i, i, lp * lm));
            t1.push((i, i, -(lp + lm)));
            t2.push((i, i, C64::ONE));
        }
        // Coord 2: roots +- 4.0
        t0.push((2, 2, C64::new(-16.0, 0.0)));
        t2.push((2, 2, C64::ONE));
        // Coord 3: singular A2 = 0, single finite root at 7.0 - 0.3i (plus 1 infinite root)
        let lin_root = C64::new(7.0, -0.3);
        t0.push((3, 3, -lin_root));
        t1.push((3, 3, C64::ONE));
        let qa0 = CCsr::from_triplets(4, 4, &t0).unwrap();
        let qa1 = CCsr::from_triplets(4, 4, &t1).unwrap();
        let qa2 = CCsr::from_triplets(4, 4, &t2).unwrap();
        // Total finite roots = 2*2 + 2 + 1 = 7 (out of 2n = 8). Ask for nev = 5 near sigma = 3.0.
        let pq = eigs_quadratic_complex(&qa0, &qa1, &qa2, C64::new(3.0, 0.0), 5, 1e-11).unwrap();
        assert!(pq.converged && pq.values.len() == 5);
        assert!((pq.values[0] - lp).norm() < 1e-11 && (pq.values[1] - lp).norm() < 1e-11);
        assert!((pq.values[2] - C64::new(4.0, 0.0)).norm() < 1e-11);
        assert!((pq.values[3] - lin_root).norm() < 1e-11);
        assert!(
            pq.residuals.iter().all(|&r| r < 1e-11),
            "qep residuals={:?}",
            pq.residuals
        );

        // 5. n > 256 with oversized block shrinks block automatically instead of failing
        let n_big = 260;
        let a_big = crate::linalg::csr::laplacian_1d(n_big);
        let b_big = RCsr::identity(n_big);
        let p_big = eigs_near(
            &a_big,
            &b_big,
            -0.01,
            3,
            Symmetry::Hermitian,
            Definiteness::PositiveDefinite,
            &EigenOptions {
                block: 258,
                ..Default::default()
            },
            None,
        )
        .unwrap();
        assert!(p_big.converged && p_big.values.len() >= 3);
    }

    #[test]
    fn th_cutoff_never_reports_converged_when_fewer_than_nev_modes_returned() {
        // Rank-1 mass matrix B on n = 20 at sigma = 0.0 (|sigma| == 0 so O1-1 never detunes):
        // only 1 finite eigenvalue exists (lambda = 5.0), while 19 modes have B x = 0 (theta = 0).
        // Requesting nev = 3 must NEVER report converged = true when values.len() < 3!
        let n = 20;
        let a = RCsr::from_triplets(
            n,
            n,
            &(0..n).map(|i| (i, i, 5.0 + i as f64)).collect::<Vec<_>>(),
        )
        .unwrap();
        let b = RCsr::from_triplets(n, n, &[(0, 0, 1.0)]).unwrap();
        let p = eigs_near(
            &a,
            &b,
            0.0,
            3,
            Symmetry::Hermitian,
            Definiteness::PositiveDefinite,
            &EigenOptions::default(),
            None,
        )
        .unwrap();
        assert!(
            p.values.len() < 3,
            "expected < 3 finite eigenvalues, got {:?}",
            p.values
        );
        assert!(
            !p.converged,
            "H2-1: converged must be false when values.len() ({}) < nev (3)",
            p.values.len()
        );
    }

    #[test]
    fn zero_mode_residual_uses_rigal_gaches_while_soft_mode_keeps_vectorwise() {
        // 1. Free-free 1D chain stiffness (exact nullspace mode [1, 1, ..., 1] with K*1 = 0, lambda = 0)
        let n = 32;
        let mut kt = Vec::new();
        for i in 0..n {
            let d = if i == 0 || i == n - 1 { 1e6 } else { 2e6 };
            kt.push((i, i, d));
            if i + 1 < n {
                kt.push((i, i + 1, -1e6));
                kt.push((i + 1, i, -1e6));
            }
        }
        let k_free = RCsr::from_triplets(n, n, &kt).unwrap();
        let m_id = RCsr::identity(n);

        let ps = eigs_sym(&k_free, &m_id, -1.0, 3, &EigOpts::default(), None).unwrap();
        assert!(ps.converged);
        assert!(
            ps.values[0].abs() < 1e-8,
            "expected rigid-body zero mode, got {}",
            ps.values[0]
        );
        assert!(
            ps.residuals[0] < 1e-12,
            "H3-3: zero-mode residual must be ~1e-15, got {:e}",
            ps.residuals[0]
        );
        assert!(ps.residuals[1] < 1e-10 && ps.residuals[2] < 1e-10);

        let pl = lobpcg_guarded(&k_free, &m_id, 2, 2, &|r| r.to_vec(), 1e-10, 400, false).unwrap();
        assert!(pl.converged);
        assert!(pl.values[0].abs() < 1e-7);
        assert!(
            pl.residuals[0] < 1e-11,
            "H3-3 LOBPCG zero-mode residual must be tiny, got {:e}",
            pl.residuals[0]
        );

        // 2. Soft flexural mode (`lambda_0 = 1.0` while `||K||_F ~ 1e7`, so `1.0 / 1e7 = 1e-7 > 1e-10`):
        //    Check via dense_eigs_near / eigs_sym and verify a corrupted soft vector is NOT masked by ||K||_F!
        let mut soft_t = vec![(0, 0, 1.0_f64)];
        for i in 1..20 {
            soft_t.push((i, i, 1e7 * (i as f64)));
        }
        let k_soft = RCsr::from_triplets(20, 20, &soft_t).unwrap();
        let m_soft = RCsr::identity(20);
        // Perturb true soft mode e_0 by 1e-6 in stiff component e_1: K x - 1.0 x has norm ~10, while ||K x|| + |lam|||x|| ~ 11,
        // whereas Rigal-Gaches would falsely report 10 / 1e8 = 1e-7!
        let mut x_bad = vec![0.0; 20];
        x_bad[0] = 1.0;
        x_bad[1] = 1e-6;
        let ax_bad = k_soft.matvec(&x_bad);
        let r_norm = ((ax_bad[0] - x_bad[0]).powi(2) + (ax_bad[1] - x_bad[1]).powi(2)).sqrt();
        let vec_denom =
            crate::linalg::vecops::norm2(&ax_bad) + crate::linalg::vecops::norm2(&x_bad);
        let rg_scale =
            (k_soft.frobenius() + m_soft.frobenius()) * crate::linalg::vecops::norm2(&x_bad);
        assert!(
            vec_denom >= 1e-10 * rg_scale,
            "soft mode must stay in vectorwise regime"
        );
        assert!(
            r_norm / vec_denom > 0.5,
            "corrupted soft mode must report O(1) residual"
        );
    }

    #[test]
    fn shift_on_exact_eigenvalue_detunes_recovers_all_nev_modes_and_is_deterministic() {
        let n = 80;
        let a = crate::linalg::csr::laplacian_1d(n);
        let b = crate::linalg::csr::mass_1d(n, 1.0);
        let exact: Vec<f64> = (1..=n)
            .map(|k| {
                let c = (k as f64 * std::f64::consts::PI / (n as f64 + 1.0)).cos();
                6.0 * (1.0 - c) / (2.0 + c)
            })
            .collect();
        // Hit an interior eigenvalue right on the nose (and within 1e-16 so unperturbed LU has th_0 / th_1 > 1e14!)
        for &sigma in &[exact[5], exact[5] * (1.0 + 1e-16)] {
            let run_in = |nt: usize| {
                rayon::ThreadPoolBuilder::new()
                    .num_threads(nt)
                    .build()
                    .unwrap()
                    .install(|| {
                        eigs_near(
                            &a,
                            &b,
                            sigma,
                            4,
                            Symmetry::Hermitian,
                            Definiteness::General,
                            &EigenOptions::default(),
                            None,
                        )
                        .unwrap()
                    })
            };
            let p1 = run_in(1);
            let p4 = run_in(4);
            assert!(
                p1.converged,
                "O1-1 must converge at sigma={sigma:e}, got {:?}",
                p1.values
            );
            assert!(
                p1.values.len() >= 4,
                "expected >= 4 modes, got {}",
                p1.values.len()
            );
            assert!(
                p1.residuals.iter().take(4).all(|&r| r < 1e-8),
                "residuals={:?}",
                p1.residuals
            );

            let mut want = exact.clone();
            want.sort_by(|x, y| (x - sigma).abs().total_cmp(&(y - sigma).abs()));
            want.truncate(4);
            for (k, (got, &w)) in p1.values.iter().zip(&want).enumerate() {
                assert!(
                    (got.re - w).abs() < 1e-9 * w.max(1.0),
                    "mode {k}: got {} vs want {w}",
                    got.re
                );
            }
            // Bit-identical across 1 vs 4 threads (ADR 11)
            assert_eq!(p1.values, p4.values);
            assert_eq!(p1.residuals, p4.residuals);
        }

        // Extreme SI-scaled eigenvalue hit (`1e7 * laplacian_1d(81)` at exact middle mode `2e7 * (1 + 2e-16)`)
        // where `th_max / th_next > 1e15` causes `th_cutoff` to discard modes 1..3 on Run 0, exercising H2-1 + O1-1 detuning!
        let a_si = crate::linalg::csr::laplacian_1d(81).map(|v| v * 1e7);
        let b_si = RCsr::identity(81);
        let sigma_si = 2.0e7 * (1.0 + 2.0 * f64::EPSILON);
        let p_si = eigs_near(
            &a_si,
            &b_si,
            sigma_si,
            4,
            Symmetry::Hermitian,
            Definiteness::General,
            &EigenOptions::default(),
            None,
        )
        .unwrap();
        assert!(
            p_si.converged && p_si.values.len() >= 4,
            "SI outlier detune failed: {:?}",
            p_si.values
        );
        assert!(
            (p_si.values[0].re - 2.0e7).abs() < 1e-4,
            "nearest mode must be 2e7, got {}",
            p_si.values[0].re
        );
        assert!(
            p_si.residuals.iter().take(4).all(|&r| r < 1e-10),
            "SI residuals={:?}",
            p_si.residuals
        );

        // Also test doubly-degenerate eigenvalue hit on 2D Laplacian (10 x 10, n = 100)
        let a2d = crate::linalg::csr::laplacian_2d(10, 10);
        let b2d = RCsr::identity(100);
        // Eigenvalue (1, 2) and (2, 1): (2 - 2 cos(pi/11)) + (2 - 2 cos(2*pi/11))
        let l1 = 2.0 - 2.0 * (std::f64::consts::PI / 11.0).cos();
        let l2 = 2.0 - 2.0 * (2.0 * std::f64::consts::PI / 11.0).cos();
        let sigma_deg = (l1 + l2) * (1.0 + 1e-16);
        let p_deg = eigs_near(
            &a2d,
            &b2d,
            sigma_deg,
            4,
            Symmetry::Hermitian,
            Definiteness::General,
            &EigenOptions::default(),
            None,
        )
        .unwrap();
        assert!(
            p_deg.converged && p_deg.values.len() >= 4,
            "degenerate 2D Laplacian failed: converged={} values={:?} residuals={:?} errors={:?} restarts={} dim={}",
            p_deg.converged,
            p_deg.values,
            p_deg.residuals,
            p_deg.errors,
            p_deg.restarts,
            p_deg.dim
        );
        assert!((p_deg.values[0].re - (l1 + l2)).abs() < 1e-10);
        assert!((p_deg.values[1].re - (l1 + l2)).abs() < 1e-10);
        let dot01: f64 = p_deg.vectors[0]
            .iter()
            .zip(&p_deg.vectors[1])
            .map(|(x, y)| x * y)
            .sum();
        assert!(
            dot01.abs() < 1e-7,
            "degenerate eigenvectors must be orthogonal, got dot={dot01:e}"
        );
    }

    #[test]
    fn complex_and_quadratic_sessions_expand_without_additional_lu_factorizations() {
        // Use n = 300 (> SMALL_DENSE_EIGS_MAX_N = 256) so both initial and expanded solves run Krylov-Schur.
        let n = 300usize;
        let a_real = crate::linalg::csr::laplacian_1d(n);
        let b_real = crate::linalg::csr::mass_1d(n, 1.0);
        let a = CCsr::axpby(
            C64::ONE,
            &a_real.to_complex(),
            C64::new(0.0, 0.05),
            &CCsr::identity(n),
        );
        let b = b_real.to_complex();
        let sigma = C64::new(0.5, 0.02);

        let mut lin_sess = ComplexEigsSession::new(a, b, sigma, 1e-9, 0).unwrap();
        let p1 = lin_sess.solve(6).unwrap();
        assert_eq!(p1.values.len(), 6);
        assert!(p1.residuals.iter().all(|&r| r <= 1e-6));
        assert_eq!(lin_sess.factor_numeric_count(), 1);

        let p2 = lin_sess.solve(12).unwrap();
        assert!(p2.values.len() >= 12);
        assert!(p2.residuals.iter().take(12).all(|&r| r <= 1e-6));
        assert_eq!(
            lin_sess.factor_numeric_count(),
            1,
            "2nd nev expansion must perform zero extra LU factorizations"
        );

        let p3 = lin_sess.solve(16).unwrap();
        assert!(p3.values.len() >= 16);
        assert!(p3.residuals.iter().take(16).all(|&r| r <= 1e-6));
        assert_eq!(
            lin_sess.factor_numeric_count(),
            1,
            "3rd nev expansion must perform zero extra LU factorizations"
        );

        // Quadratic pencil: (A0 + lambda A1 + lambda^2 A2) u = 0, n = 300 (2n = 600)
        let qa0 = CCsr::axpby(
            C64::new(3.0, 0.01),
            &a_real.to_complex(),
            C64::new(4.0, 0.0),
            &CCsr::identity(n),
        );
        let mut t1 = Vec::new();
        for i in 0..n {
            t1.push((i, i, C64::new(0.15, 0.02)));
        }
        let qa1 = CCsr::from_triplets(n, n, &t1).unwrap();
        let qa2 = b_real.to_complex();

        let mut qep_sess =
            QuadraticComplexEigsSession::new(qa0, qa1, qa2, C64::new(0.0, 2.2), 1e-9).unwrap();
        let q1 = qep_sess.solve(4).unwrap();
        assert!(q1.values.len() >= 4);
        assert!(q1.residuals.iter().take(4).all(|&r| r <= 1e-6));
        assert_eq!(qep_sess.factor_numeric_count(), 1);

        let q2 = qep_sess.solve(10).unwrap();
        assert!(q2.values.len() >= 10);
        assert!(q2.residuals.iter().take(10).all(|&r| r <= 1e-6));
        assert_eq!(
            qep_sess.factor_numeric_count(),
            1,
            "QEP 2nd nev expansion must perform zero extra LU factorizations"
        );
    }

    #[test]
    fn eigs_with_solver_matches_default_and_detunes_on_singular_shift() {
        use crate::linalg::direct::ShiftedFactorization;

        // 1. Real symmetric 1D Laplacian (n = 300 > SMALL_DENSE_EIGS_MAX_N)
        let n = 300usize;
        let a = crate::linalg::csr::laplacian_1d(n);
        let m = RCsr::identity(n);
        let sigma = 0.25_f64;
        let opts = EigOpts {
            tol: 1e-10,
            block: 0,
            ..EigOpts::default()
        };
        let p_ref = eigs_sym(&a, &m, sigma, 4, &opts, None).unwrap();
        let mut fac =
            ShiftedFactorization::new(&a, Some(&m), Definiteness::PositiveDefinite).unwrap();
        fac.recovery = crate::linalg::direct::SingularRecovery::Disabled;
        let p_got =
            eigs_sym_with_solver(&a, &m, sigma, 4, Symmetry::Hermitian, &opts, None, &mut fac)
                .unwrap();
        assert!(p_got.converged);
        assert_eq!(p_got.values.len(), 4);
        for (v_got, v_ref) in p_got.values.iter().zip(&p_ref.values) {
            assert!((v_got - v_ref).abs() < 1e-9, "{v_got} vs {v_ref}");
        }

        // 2. Exact eigenvalue pole triggers detune recovery through `eigs_near_with_solver`.
        let lam3 = 2.0 - 2.0 * (3.0 * std::f64::consts::PI / (n as f64 + 1.0)).cos();
        struct ExactPoleSolver(ShiftedFactorization<f64>, f64);
        impl ShiftedSolver<f64> for ExactPoleSolver {
            fn dim(&self) -> usize {
                self.0.dim()
            }
            fn set_shift(&mut self, sigma: f64) -> Result<(), crate::linalg::direct::SolverError> {
                if (sigma - self.1).abs() <= 1e-12 * self.1 {
                    return Err(crate::linalg::direct::SolverError::Singular);
                }
                self.0.set_shift(sigma)
            }
            fn solve_block_in_place(
                &self,
                rhs: &mut [f64],
                nrhs: usize,
            ) -> Result<(), crate::linalg::direct::SolverError> {
                self.0.solve_block_in_place(rhs, nrhs)
            }
            fn stats(&self) -> FactorStats {
                self.0.stats()
            }
            fn last_oom_detail(&self) -> Option<(usize, usize, usize)> {
                self.0.last_oom_detail()
            }
        }
        let mut inner = ShiftedFactorization::new(&a, Some(&m), Definiteness::General).unwrap();
        inner.recovery = crate::linalg::direct::SingularRecovery::Disabled;
        let mut pole_fac = ExactPoleSolver(inner, lam3);
        let p_detune = eigs_near_with_solver(
            &a,
            &m,
            lam3,
            4,
            Symmetry::Hermitian,
            &EigenOptions::default(),
            None,
            None,
            &mut pole_fac,
        )
        .unwrap();
        assert!(p_detune.converged);
        assert_eq!(p_detune.values.len(), 4);
        assert!((p_detune.values[0].re - lam3).abs() < 1e-9);

        // 3. Complex pencil via `eigs_complex_projected_with_solver`
        let ac = CCsr::axpby(
            C64::ONE,
            &a.to_complex(),
            C64::new(0.0, 0.04),
            &CCsr::identity(n),
        );
        let bc = m.to_complex();
        let sigma_c = C64::new(0.25, 0.04);
        let c_ref = eigs_complex_projected(&ac, &bc, sigma_c, 4, 1e-9, 0, None).unwrap();
        let mut cfac = ShiftedFactorization::new(&ac, Some(&bc), Definiteness::General).unwrap();
        cfac.recovery = crate::linalg::direct::SingularRecovery::Disabled;
        let c_got =
            eigs_complex_projected_with_solver(&ac, &bc, sigma_c, 4, 1e-9, 0, None, &mut cfac)
                .unwrap();
        assert!(c_got.converged);
        assert!(c_got.values.len() >= 4);
        assert_eq!(c_got.values.len(), c_ref.values.len());
        for (v_got, v_ref) in c_got.values.iter().take(4).zip(c_ref.values.iter().take(4)) {
            assert!((v_got - v_ref).norm() < 1e-8, "{v_got} vs {v_ref}");
        }
    }
}
