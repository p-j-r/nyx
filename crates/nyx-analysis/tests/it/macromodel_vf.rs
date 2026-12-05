// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

use femcore::linalg::dense::Dense;
use femcore::linalg::scalar::C64;
use nyx_analysis::macromodel::{
    eval_macromodel_s, fit_s_macromodel, verify_spice_subcircuit_s_matrix, MacromodelOptions,
};
use nyx_analysis::pce::{fit_pce, PceDistribution, PceOptions, PceParamSpec};
use std::f64::consts::PI;

fn coupled_rlc_2port_s_matrices(freqs_hz: &[f64]) -> Vec<Dense<C64>> {
    let z0 = 50.0_f64;
    // Shunt branches Y_1, Y_2 and pi-coupling admittance Y_m of a passive reciprocal 2-port RLC filter
    let c1 = 0.8e-12_f64;
    let l1 = 1.4e-9_f64;
    let r1 = 220.0_f64;
    let c2 = 0.7e-12_f64;
    let r2 = 250.0_f64;
    let rm = 25.0_f64;
    let lm = 2.0e-9_f64;
    let cm = 0.45e-12_f64;

    freqs_hz
        .iter()
        .map(|&f| {
            let w = 2.0 * PI * f;
            let s = C64::new(0.0, w);
            let y1 = C64::new(1.0 / r1, 0.0) + s * c1 + C64::ONE / (s * l1);
            let y2 = C64::new(1.0 / r2, 0.0) + s * c2;
            let zm = C64::new(rm, 0.0) + s * lm + C64::ONE / (s * cm);
            let ym = C64::ONE / zm;

            let y11 = y1 + ym;
            let y22 = y2 + ym;
            let y12 = -ym;

            // S = (I - Z0 * Y)(I + Z0 * Y)^{-1}
            let a11 = C64::ONE + z0 * y11;
            let a22 = C64::ONE + z0 * y22;
            let a12 = z0 * y12;
            let det = a11 * a22 - a12 * a12;
            let inv11 = a22 / det;
            let inv22 = a11 / det;
            let inv12 = -a12 / det;

            let n11 = C64::ONE - z0 * y11;
            let n22 = C64::ONE - z0 * y22;
            let n12 = -z0 * y12;

            let mut out = Dense::zeros(2, 2);
            out[(0, 0)] = n11 * inv11 + n12 * inv12;
            out[(0, 1)] = n11 * inv12 + n12 * inv22;
            out[(1, 0)] = n12 * inv11 + n22 * inv12;
            out[(1, 1)] = n12 * inv12 + n22 * inv22;
            out
        })
        .collect()
}

fn svd_2x2_max(m: &Dense<C64>) -> f64 {
    // Largest singular value of 2x2 matrix sqrt(lambda_max(M^H M))
    let a = m[(0, 0)].norm_sqr() + m[(1, 0)].norm_sqr();
    let d = m[(0, 1)].norm_sqr() + m[(1, 1)].norm_sqr();
    let b = m[(0, 0)].conj() * m[(0, 1)] + m[(1, 0)].conj() * m[(1, 1)];
    let tr = a + d;
    let diff = a - d;
    let disc = (diff * diff + 4.0 * b.norm_sqr()).sqrt();
    (0.5 * (tr + disc)).max(0.0).sqrt()
}

#[test]
fn two_port_coupled_rlc_vf_passivity_kyp_and_spice_round_trip() {
    let freqs_hz: Vec<f64> = (0..101).map(|i| 1.0e9 + (i as f64) * 7.0e9 / 100.0).collect();
    let s_mats = coupled_rlc_2port_s_matrices(&freqs_hz);
    for (k, s) in s_mats.iter().enumerate() {
        assert!(svd_2x2_max(s) < 1.0, "input sample {k} should be passive");
        assert!((s[(0, 1)] - s[(1, 0)]).norm() < 1e-14);
    }

    let ports = vec!["p1".to_string(), "p2".to_string()];
    let opts = MacromodelOptions {
        order: 8,
        max_vf_iters: 16,
        enforce_passivity: true,
        enforce_reciprocal: None,
        z0_ohm: Some(vec![50.0, 50.0]),
        model_name: "rlc_2port".to_string(),
        max_passivity_iters: 20,
    };

    let rep = fit_s_macromodel(&ports, &freqs_hz, &s_mats, &opts).unwrap();
    assert!(rep.is_reciprocal);
    assert!(rep.vf_rms_err < 1.0e-4, "vf_rms_err = {}", rep.vf_rms_err);
    assert!(rep.final_rms_err < 1.0e-4, "final_rms_err = {}", rep.final_rms_err);
    assert!(rep.max_rel_err < 1.0e-3, "max_rel_err = {}", rep.max_rel_err);

    // Hamiltonian global passivity & KYP/Youla certificate
    assert!(rep.passivity.is_globally_passive, "{:?}", rep.passivity);
    assert!(rep.passivity.max_sigma_after <= 1.0 + 1.0e-9, "max_sigma_after={}", rep.passivity.max_sigma_after);
    assert!(rep.passivity.crossover_freqs_hz_after.is_empty());
    assert!(rep.passivity.kyp_certificate.is_passive, "{:?}", rep.passivity.kyp_certificate);
    assert!(rep.passivity.kyp_certificate.min_p_eig > 0.0);
    assert!(rep.passivity.kyp_certificate.max_youla_factorization_err < 1.0e-5);

    // Independent SPICE3 netlist MNA round-trip
    let check_freqs: Vec<f64> = (0..17).map(|i| 1.2e9 + (i as f64) * 6.5e9 / 16.0).collect();
    let s_direct = eval_macromodel_s(&rep, &check_freqs).unwrap();
    let s_spice = verify_spice_subcircuit_s_matrix(&rep.spice_subckt, &check_freqs, &rep.z0_ohm).unwrap();
    let mut max_diff = 0.0_f64;
    for (sd, ss) in s_direct.iter().zip(&s_spice) {
        let mut sq = 0.0;
        for i in 0..2 {
            for j in 0..2 {
                sq += (sd[(i, j)] - ss[(i, j)]).norm_sqr();
            }
        }
        max_diff = max_diff.max(sq.sqrt());
    }
    assert!(max_diff < 1.0e-6, "SPICE MNA round-trip diff = {max_diff}");
    assert!(rep.spice_subckt.contains(".subckt rlc_2port p1 p2 ref"));
    assert!(rep.verilog_a.contains("module rlc_2port(p1, p2, ref);"));
    assert!(rep.verilog_a.contains("ddt("));
}

#[test]
fn active_perturbation_triggers_hamiltonian_passivity_enforcement() {
    let freqs_hz: Vec<f64> = (0..101).map(|i| 1.0e9 + (i as f64) * 7.0e9 / 100.0).collect();
    let mut s_mats = coupled_rlc_2port_s_matrices(&freqs_hz);
    // Inject causal-like Lorentzian gain bump around 4.5 GHz pushing sigma_max well above 1.0
    for (&f, s) in freqs_hz.iter().zip(s_mats.iter_mut()) {
        let df = (f - 4.5e9) / 0.35e9;
        let lor = C64::new(0.45, 0.0) / C64::new(1.0, df);
        s[(0, 1)] += lor;
        s[(1, 0)] += lor;
        s[(0, 0)] += lor * 0.25;
    }

    let opts = MacromodelOptions {
        order: 10,
        max_vf_iters: 16,
        enforce_passivity: true,
        enforce_reciprocal: Some(true),
        z0_ohm: Some(vec![50.0, 50.0]),
        model_name: "active_bump".to_string(),
        max_passivity_iters: 24,
    };
    let rep = fit_s_macromodel(&["p1".to_string(), "p2".to_string()], &freqs_hz, &s_mats, &opts).unwrap();
    assert!(rep.passivity.max_sigma_before > 1.08, "expected active bump before enforcement, got {:?}", rep.passivity);
    assert!(!rep.passivity.crossover_freqs_hz_before.is_empty());
    assert!(rep.passivity.was_enforced);
    assert!(rep.passivity.enforcement_iters > 0);
    assert!(rep.passivity.is_globally_passive, "{:?}", rep.passivity);
    assert!(rep.passivity.max_sigma_after <= 1.0 + 1.0e-9, "max_sigma_after={}", rep.passivity.max_sigma_after);
    assert!(rep.passivity.crossover_freqs_hz_after.is_empty(), "{:?}", rep.passivity.crossover_freqs_hz_after);
    assert!(rep.passivity.kyp_certificate.is_passive, "{:?}", rep.passivity.kyp_certificate);
}

#[test]
fn macromodel_and_pce_zero_ulp_deterministic_across_threads() {
    if std::env::var("NYX_DET_CHILD").ok().as_deref() == Some("1") {
        let freqs_hz: Vec<f64> = (0..81).map(|i| 1.5e9 + (i as f64) * 5.0e9 / 80.0).collect();
        let s_mats = coupled_rlc_2port_s_matrices(&freqs_hz);
        let mm = fit_s_macromodel(
            &["p1".to_string(), "p2".to_string()],
            &freqs_hz,
            &s_mats,
            &MacromodelOptions { order: 6, ..Default::default() },
        )
        .unwrap();
        let params = vec![
            PceParamSpec { name: "x1".into(), dist: PceDistribution::Uniform { min: -1.0, max: 1.0 } },
            PceParamSpec { name: "x2".into(), dist: PceDistribution::Normal { mean: 0.0, sigma: 1.0 } },
        ];
        let mut samples = Vec::new();
        let mut values = Vec::new();
        for i in 0..9usize {
            for j in 0..9usize {
                let x1 = -0.9 + 1.8 * (i as f64 / 8.0);
                let x2 = -1.6 + 3.2 * (j as f64 / 8.0);
                samples.push(vec![x1, x2]);
                values.push(1.0 + 0.5 * x1 - 0.3 * x2 + 0.25 * x1 * x1 + 0.4 * x1 * x2);
            }
        }
        let pce = fit_pce(&params, &samples, &values, &PceOptions::default()).unwrap();
        let digest = serde_json::to_string(&(&mm.poles_and_residues, &mm.d_matrix, &pce)).unwrap();
        println!("DET_PAYLOAD:{digest}");
        return;
    }

    let exe = std::env::current_exe().unwrap();
    let run_with_threads = |threads: &str| -> String {
        let out = std::process::Command::new(&exe)
            .arg("--exact")
            .arg("macromodel_vf::macromodel_and_pce_zero_ulp_deterministic_across_threads")
            .arg("--nocapture")
            .env("NYX_DET_CHILD", "1")
            .env("NYX_THREADS", threads)
            .output()
            .unwrap();
        assert!(out.status.success(), "child failed ({threads}): {}", String::from_utf8_lossy(&out.stderr));
        let txt = String::from_utf8(out.stdout).unwrap();
        txt.lines().find_map(|l| l.strip_prefix("DET_PAYLOAD:")).expect("DET_PAYLOAD marker missing").to_string()
    };

    let d1 = run_with_threads("1");
    let d8 = run_with_threads("8");
    assert!(!d1.is_empty());
    assert_eq!(d1, d8, "0-ULP thread determinism violated between NYX_THREADS=1 and 8");
}
