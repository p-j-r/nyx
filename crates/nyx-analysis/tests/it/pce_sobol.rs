// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification tests for guarded Polynomial Chaos Expansion (PCE) and analytic Sobol' indices (`ADR 0153`).

use femcore::linalg::rng::SplitMix64;
use nyx_analysis::pce::{eval_pce, fit_pce, PceDistribution, PceOptions, PceParamSpec};
use std::f64::consts::PI;

fn deterministic_halton_unit(n_samples: usize, dim: usize, seed: u64) -> Vec<Vec<f64>> {
    // Halton sequence with prime bases + SplitMix64 Cranley–Patterson shift gives uniform coverage without nyx-engine dep.
    const PRIMES: [u64; 8] = [2, 3, 5, 7, 11, 13, 17, 19];
    let mut rng = SplitMix64::new(seed);
    let shifts: Vec<f64> = (0..dim).map(|_| (rng.next_u64() as f64) / (u64::MAX as f64)).collect();
    let mut pts = Vec::with_capacity(n_samples);
    for i in 1..=n_samples {
        let mut row = Vec::with_capacity(dim);
        for d in 0..dim {
            let b = PRIMES[d] as f64;
            let mut f = 1.0_f64;
            let mut r = 0.0_f64;
            let mut n = i as u64;
            while n > 0 {
                f /= b;
                r += f * ((n % PRIMES[d]) as f64);
                n /= PRIMES[d];
            }
            let u = (r + shifts[d]).fract();
            row.push(u.clamp(1.0e-12, 1.0 - 1.0e-12));
        }
        pts.push(row);
    }
    pts
}

#[test]
fn ishigami_pce_analytic_moments_and_sobol_indices_match_exact() {
    let params = vec![
        PceParamSpec { name: "x1".into(), dist: PceDistribution::Uniform { min: -PI, max: PI } },
        PceParamSpec { name: "x2".into(), dist: PceDistribution::Uniform { min: -PI, max: PI } },
        PceParamSpec { name: "x3".into(), dist: PceDistribution::Uniform { min: -PI, max: PI } },
    ];
    let unit = deterministic_halton_unit(1024, 3, 0x5043_455F_4953_4849);
    let samples: Vec<Vec<f64>> =
        unit.into_iter().map(|row| row.into_iter().map(|u| -PI + 2.0 * PI * u).collect()).collect();
    let values: Vec<f64> =
        samples.iter().map(|x| x[0].sin() + 7.0 * x[1].sin().powi(2) + 0.1 * x[2].powi(4) * x[0].sin()).collect();

    let opts = PceOptions {
        max_degree: 14,
        q_norm: 0.75,
        min_q2_loo: 0.9999,
        strict_guard: true,
        qoi_name: "ishigami".into(),
        unit: "1".into(),
    };
    let rep = fit_pce(&params, &samples, &values, &opts).expect("Ishigami PCE fits cleanly");
    assert!(rep.certified);
    assert!(rep.q2_loo >= 0.9999, "q2_loo = {}", rep.q2_loo);

    let a = 7.0_f64;
    let b = 0.1_f64;
    let pi4 = PI.powi(4);
    let pi8 = PI.powi(8);
    let exact_mean = a / 2.0;
    let v1 = 0.5 * (1.0 + b * pi4 / 5.0).powi(2);
    let v2 = a * a / 8.0;
    let v_tot = a * a / 8.0 + b * pi4 / 5.0 + b * b * pi8 / 18.0 + 0.5;
    let v_t1 = v1 + 0.5 * b * b * pi8 * (1.0 / 9.0 - 1.0 / 25.0);
    let v_t3 = 0.5 * b * b * pi8 * (1.0 / 9.0 - 1.0 / 25.0);

    assert!((rep.mean - exact_mean).abs() < 1e-4, "mean {} vs {}", rep.mean, exact_mean);
    assert!(
        (rep.variance - v_tot).abs() < 1e-3 && ((rep.variance - v_tot) / v_tot).abs() < 1e-4,
        "var {} vs {}",
        rep.variance,
        v_tot
    );
    assert!((rep.sobol_first["x1"] - v1 / v_tot).abs() < 1e-4);
    assert!((rep.sobol_first["x2"] - v2 / v_tot).abs() < 1e-4);
    assert!(rep.sobol_first["x3"].abs() < 1e-4);
    assert!((rep.sobol_total["x1"] - v_t1 / v_tot).abs() < 1e-4);
    assert!((rep.sobol_total["x2"] - v2 / v_tot).abs() < 1e-4);
    assert!((rep.sobol_total["x3"] - v_t3 / v_tot).abs() < 1e-4);

    // Verify evaluation accuracy at an unseen test point
    let pt: [f64; 3] = [0.7, -1.1, 1.4];
    let exact_pt = pt[0].sin() + 7.0 * pt[1].sin().powi(2) + 0.1 * pt[2].powi(4) * pt[0].sin();
    let pred_pt = eval_pce(&rep, &params, &pt).unwrap();
    assert!((pred_pt - exact_pt).abs() < 5e-3, "pred {pred_pt} vs exact {exact_pt}");
}

#[test]
fn hermite_gaussian_exact_moments_and_determinism() {
    // f(x1, x2) = 2 + 3 * x1 + x1^2 + 0.5 * x1 * x2 with x1 ~ N(1, 0.5^2), x2 ~ N(-0.5, 0.25^2)
    let params = vec![
        PceParamSpec { name: "x1".into(), dist: PceDistribution::Normal { mean: 1.0, sigma: 0.5 } },
        PceParamSpec { name: "x2".into(), dist: PceDistribution::Normal { mean: -0.5, sigma: 0.25 } },
    ];
    let unit = deterministic_halton_unit(64, 2, 0x4845_524D);
    // Use inverse normal approx on unit square or deterministic grid in z-space
    let samples: Vec<Vec<f64>> = unit
        .into_iter()
        .map(|u| {
            let z0 = (u[0] - 0.5) * 4.0;
            let z1 = (u[1] - 0.5) * 4.0;
            vec![1.0 + 0.5 * z0, -0.5 + 0.25 * z1]
        })
        .collect();
    let values: Vec<f64> = samples.iter().map(|x| 2.0 + 3.0 * x[0] + x[0] * x[0] + 0.5 * x[0] * x[1]).collect();
    let opts = PceOptions {
        max_degree: 4,
        q_norm: 1.0,
        min_q2_loo: 0.999999,
        strict_guard: true,
        qoi_name: "hermite_poly".into(),
        unit: "1".into(),
    };
    let rep_a = fit_pce(&params, &samples, &values, &opts).unwrap();
    let rep_b = fit_pce(&params, &samples, &values, &opts).unwrap();
    assert_eq!(serde_json::to_string(&rep_a).unwrap(), serde_json::to_string(&rep_b).unwrap());

    // Exact: x1 = 1 + 0.5 Z1, x2 = -0.5 + 0.25 Z2
    // f = 2 + 3(1 + 0.5 Z1) + (1 + Z1 + 0.25 Z1^2) + 0.5(1 + 0.5 Z1)(-0.5 + 0.25 Z2)
    // E[Z1^2] = 1 -> mean = 2 + 3 + 1 + 0.25 - 0.25 = 6.0
    // V(X1 term) = Var(2.375 Z1 + 0.25 Z1^2) = 2.375^2 + 2*(0.25^2) = 5.640625 + 0.125 = 5.765625
    // V(X2 linear) = Var(0.125 Z2) = 0.015625; V(interaction 0.0625 Z1 Z2) = 0.0625^2 = 0.00390625
    let exact_mean = 6.0;
    let exact_var = 2.375_f64.powi(2) + 2.0 * 0.25_f64.powi(2) + 0.125_f64.powi(2) + 0.0625_f64.powi(2);
    assert!((rep_a.mean - exact_mean).abs() < 1e-10, "{} vs {exact_mean}", rep_a.mean);
    assert!((rep_a.variance - exact_var).abs() < 1e-10, "{} vs {exact_var}", rep_a.variance);
    assert!((rep_a.sobol_first["x1"] - 5.765625 / exact_var).abs() < 1e-10);
    assert!((rep_a.sobol_first["x2"] - 0.015625 / exact_var).abs() < 1e-10);
    assert!((rep_a.sobol_total["x2"] - (0.015625 + 0.00390625) / exact_var).abs() < 1e-10);
}

#[test]
fn sharp_high_q_lorentzian_triggers_q2_guard_and_isolates_epistemic_interval() {
    let params =
        vec![PceParamSpec { name: "detuning".into(), dist: PceDistribution::Uniform { min: -0.01, max: 0.01 } }];
    let n = 64;
    let samples: Vec<Vec<f64>> = (0..n).map(|i| vec![-0.01 + 0.02 * ((i as f64 + 0.5) / (n as f64))]).collect();
    let q = 1.0e4_f64;
    let values: Vec<f64> = samples.iter().map(|x| 1.0 / (1.0 + (2.0 * q * x[0]).powi(2))).collect();

    let strict_opts = PceOptions {
        max_degree: 8,
        q_norm: 1.0,
        min_q2_loo: 0.99,
        strict_guard: true,
        qoi_name: "lorentzian".into(),
        unit: "1".into(),
    };
    let err = fit_pce(&params, &samples, &values, &strict_opts)
        .expect_err("sharp high-Q resonance must fail Q^2_LOO >= 0.99 strict guard")
        .to_string();
    assert!(err.contains("Q^2_LOO"), "{err}");

    let soft_opts = PceOptions { strict_guard: false, ..strict_opts };
    let rep = fit_pce(&params, &samples, &values, &soft_opts).unwrap();
    assert!(!rep.certified);
    assert!(rep.q2_loo < 0.99, "q2_loo = {}", rep.q2_loo);
    assert!(rep.epistemic_surrogate.half_width > 0.0);
    // Epistemic LOO interval is strictly isolated from aleatoric std_dev
    let aleatoric = rep.uq_quantity.aleatoric.as_ref().unwrap();
    assert!((aleatoric.mc_sigma - rep.std_dev).abs() < 1e-14);
    assert_eq!(rep.uq_quantity.epistemic.as_ref().unwrap(), &rep.epistemic_surrogate);
    assert!(rep.uq_quantity.outer_envelope.is_some());
}
