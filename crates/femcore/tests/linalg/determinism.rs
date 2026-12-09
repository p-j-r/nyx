// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
#![allow(clippy::needless_range_loop)] // index loops mirror the mathematics in these tests
//! Results must not depend on the number of threads (fixed chunking, ordered folds).

use femcore::linalg::csr::{laplacian_2d, mass_1d};
use femcore::linalg::eps::{krylov_schur, EpsOptions};
use femcore::linalg::{vecops, Csr, LinearOperator, Scalar, C64};

fn in_pool<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> R {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
        .install(f)
}

fn run<T: Scalar + femcore::linalg::faer_glue::FaerScalar>(
    a: &Csr<T>,
    weight: Option<&dyn LinearOperator<T>>,
    opts: &EpsOptions,
) -> (Vec<femcore::linalg::C64>, Vec<T>, usize) {
    let r = krylov_schur(a, weight, None, opts).unwrap();
    let vecs: Vec<T> = (0..r.values.len())
        .flat_map(|i| r.vector(i).to_vec())
        .collect();
    (r.values, vecs, r.matvecs)
}

#[test]
fn krylov_schur_is_bitwise_independent_of_thread_count() {
    // n is large enough that the parallel thresholds engage.
    let a = laplacian_2d(160, 150);
    let opts = EpsOptions {
        tol: 1e-4,
        ncv: Some(24),
        max_it: Some(60),
        block_size: 2,
        ..EpsOptions::hermitian(4)
    };
    let one = in_pool(1, || run(&a, None, &opts));
    let four = in_pool(4, || run(&a, None, &opts));
    assert_eq!(one.2, four.2);
    assert_eq!(one.0, four.0, "eigenvalues differ between thread counts");
    assert!(one.1 == four.1, "eigenvectors differ between thread counts");
}

#[test]
fn weighted_complex_general_is_bitwise_independent_of_thread_count() {
    let n = 30_000;
    let a = Csr::axpby(
        C64::ONE,
        &common_lap(n),
        C64::new(0.0, 0.1),
        &Csr::identity(n),
    );
    let opts = EpsOptions {
        tol: 1e-6,
        ncv: Some(20),
        max_it: Some(60),
        ..EpsOptions::general(3)
    };
    let one = in_pool(1, || run(&a, None, &opts));
    let four = in_pool(4, || run(&a, None, &opts));
    assert_eq!(one.0, four.0);
    assert!(one.1 == four.1);
    // Weighted Hermitian path: Op = M is trivially self-adjoint in the M inner product, which
    // keeps the test independent of a factorisation. (Trait objects are not `Send`, so each
    // run builds its own.)
    let opts = EpsOptions {
        tol: 1e-6,
        ncv: Some(20),
        max_it: Some(60),
        ..EpsOptions::hermitian(3)
    };
    let weighted = || {
        let m = mass_1d(n, 1.0).to_complex();
        let w: &dyn LinearOperator<C64> = &m;
        run(&m, Some(w), &opts)
    };
    let one = in_pool(1, weighted);
    let four = in_pool(4, weighted);
    assert_eq!(one.0, four.0);
    assert!(one.1 == four.1);
}

fn common_lap(n: usize) -> Csr<C64> {
    femcore::linalg::csr::laplacian_1d(n).to_complex()
}

#[test]
fn reductions_are_bitwise_independent_of_thread_count() {
    let n = 300_001;
    let x = femcore::linalg::rng::random_vector::<C64>(n, 1);
    let y = femcore::linalg::rng::random_vector::<C64>(n, 2);
    let d1 = in_pool(1, || vecops::dotc(&x, &y));
    let d4 = in_pool(4, || vecops::dotc(&x, &y));
    assert_eq!(d1, d4);
    let a = laplacian_2d(400, 300).to_complex();
    let x = femcore::linalg::rng::random_vector::<C64>(a.nrows(), 3);
    let (mut y1, mut y4) = (vec![C64::ZERO; a.nrows()], vec![C64::ZERO; a.nrows()]);
    let s1 = in_pool(1, || a.spmv_dotc(&x, &mut y1));
    let s4 = in_pool(4, || a.spmv_dotc(&x, &mut y4));
    assert_eq!(s1, s4);
    assert_eq!(y1, y4);
}

#[test]
fn matrix_free_operator_is_bitwise_independent_of_thread_count() {
    use femcore::linalg::matfree::{Boundary, SpectralBox};
    // 14³ elements of degree 4: 57³ = 185 193 nodes, above the parallel threshold
    let op = SpectralBox::<f64>::uniform(
        4,
        &[14, 14, 14],
        &[0.1, 0.1, 0.1],
        1.0,
        -3.0,
        Boundary::Dirichlet,
    );
    let x = femcore::linalg::rng::random_vector::<f64>(op.len(), 3);
    let run = || {
        let mut y = vec![0.0; op.len()];
        op.apply(&x, &mut y);
        y
    };
    let one = in_pool(1, run);
    let four = in_pool(4, run);
    assert!(
        one == four,
        "matrix-free product differs between thread counts"
    );
}

#[test]
fn dense_gevd_and_thin_svd_are_bitwise_independent_of_thread_count() {
    use femcore::linalg::dense::Dense;
    use femcore::linalg::driver::{svd_c64_dense, thin_svd_c64};
    use femcore::linalg::faer_glue::generalized_eig_c64;

    let n = 64usize;
    let cols = 20usize;
    let a_cols: Vec<Vec<C64>> = (0..cols)
        .map(|k| femcore::linalg::rng::random_vector::<C64>(n, 11 + k as u64))
        .collect();
    let a_dense = Dense::from_fn(n, cols, |i, j| a_cols[j][i]);
    let a = Dense::from_fn(n, n, |i, j| {
        let diag = if i == j { 3.5 + 0.1 * i as f64 } else { 0.0 };
        C64::new(
            diag + 0.05 * (((i * 17 + j * 31) as f64) * 0.13).sin(),
            0.03 * (((i as isize * 11 - j as isize * 23) as f64) * 0.25).cos(),
        )
    });
    let b = Dense::from_fn(n, n, |i, j| {
        let diag = if i == j { 2.0 + 0.05 * i as f64 } else { 0.0 };
        C64::new(
            diag + 0.02 * (((i * 19 + j * 7) as f64) * 0.17).cos(),
            0.01 * (((i * 13 + j * 29) as f64) * 0.19).sin(),
        )
    });

    let (s1, u1) = in_pool(1, || thin_svd_c64(&a_cols).unwrap());
    let (s4, u4) = in_pool(4, || thin_svd_c64(&a_cols).unwrap());
    assert_eq!(s1, s4);
    assert_eq!(u1, u4);

    let (du1, ds1, dv1) = in_pool(1, || svd_c64_dense(&a_dense).unwrap());
    let (du4, ds4, dv4) = in_pool(4, || svd_c64_dense(&a_dense).unwrap());
    assert_eq!(ds1, ds4);
    for i in 0..n {
        for j in 0..cols {
            assert_eq!(du1[(i, j)], du4[(i, j)]);
        }
    }
    for i in 0..cols {
        for j in 0..cols {
            assert_eq!(dv1[(i, j)], dv4[(i, j)]);
        }
    }

    let (l1, x1) = in_pool(1, || generalized_eig_c64(&a, &b).unwrap());
    let (l4, x4) = in_pool(4, || generalized_eig_c64(&a, &b).unwrap());
    assert!(
        l1.iter().all(|v| v.is_finite()),
        "non-finite GEVD eigenvalues: {l1:?}"
    );
    for k in 0..n {
        let mut max_ax = 0.0_f64;
        let mut max_res = 0.0_f64;
        for i in 0..n {
            let ax = (0..n).fold(C64::ZERO, |s, j| s + a[(i, j)] * x1[(j, k)]);
            let bx = (0..n).fold(C64::ZERO, |s, j| s + b[(i, j)] * x1[(j, k)]);
            max_ax = max_ax.max(ax.norm());
            max_res = max_res.max((ax - l1[k] * bx).norm());
        }
        assert!(
            max_res < 1e-10 * (1.0 + max_ax),
            "GEVD residual {max_res} at col {k}"
        );
    }
    assert_eq!(l1, l4);
    for i in 0..n {
        for j in 0..n {
            assert_eq!(x1[(i, j)], x4[(i, j)]);
        }
    }
}

#[test]
fn toar_nleigs_is_bitwise_independent_of_thread_count() {
    use femcore::linalg::contour::Ellipse;
    use femcore::linalg::nep::{NepTerm, NonlinearEigenProblem};
    use femcore::linalg::nleigs::{nleigs, NleigsOptions};

    let n = 8_500usize;
    let region = Ellipse {
        center: C64::new(1.3, -0.06),
        a: 0.2,
        b: 0.15,
    };
    let run_once = || {
        let l = common_lap(n);
        let id = Csr::<C64>::identity(n);
        let p = NonlinearEigenProblem::new(vec![
            NepTerm {
                matrix: l,
                f: Box::new(|_| C64::ONE),
            },
            NepTerm {
                matrix: id,
                f: Box::new(|z| -z * z + C64::new(1.0, 0.0) * z / (z + C64::new(0.0, 0.2))),
            },
        ])
        .unwrap();
        let mut opts = NleigsOptions::new(region, 6);
        opts.singularities = vec![C64::new(0.0, -0.2)];
        let r = nleigs(&p, &opts).unwrap();
        let vals: Vec<(u64, u64)> = r
            .values
            .iter()
            .map(|v| (v.re.to_bits(), v.im.to_bits()))
            .collect();
        let vecs: Vec<(u64, u64)> = r
            .vectors
            .iter()
            .flat_map(|v| v.iter().map(|z| (z.re.to_bits(), z.im.to_bits())))
            .collect();
        let ress: Vec<u64> = r.residuals.iter().map(|x| x.to_bits()).collect();
        (vals, vecs, ress, r.matvecs, r.basis_rank)
    };
    let one = in_pool(1, run_once);
    let four = in_pool(4, run_once);
    assert_eq!(one.3, four.3);
    assert_eq!(one.4, four.4);
    assert_eq!(one.0, four.0);
    assert_eq!(one.1, four.1);
    assert_eq!(one.2, four.2);
}
