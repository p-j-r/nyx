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
pub use dense::{dense_eigh, dense_gen_eigh, pinv_f64, svd_c64_dense, thin_svd_c64, thin_svd_f64};
pub use direct::{
    backward_residual, backward_residual_many, backward_residual_with_fro, DirectSolveCheck,
    DirectSolver,
};
pub use eigs::{
    eigs_complex, eigs_complex_projected, eigs_complex_projected_mixed, eigs_general, eigs_near,
    eigs_near_mixed, eigs_quadratic_complex, eigs_real_general_near, eigs_sym, eigs_sym_indefinite,
    eigs_sym_indefinite_mixed, lobpcg_guarded, CEigPairs, EigenOptions, Pairs, Projector, STALLED,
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
}
