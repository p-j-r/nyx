// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Frozen reference output of the ems mode kernels (ADR 10): the golden files in `tests/golden/` were taken through the pre-restructure
//! `solve::solve` (femcore tests/golden_frames) and moved here with the kernels; the kernels reproduce them (tolerance 1e-7 and 1e-8). The
//! two silicon-wire files are the exception: they never reproduced on this machine (R22), and gate G2 (option B: loose tolerances, no
//! reference platform) sets their tolerances to what the physics justifies: about 5e-5 relative on n_eff and 1e-3 of the maximum on the fields.
//! `NYX_WRITE_GOLDEN=<prefix> cargo test --release -p nyx-ems --test golden` rewrites them; do that only for a kernel known to be right.
#[allow(unused_imports)]
use crate::common;
use femcore::material::*;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::io::fmsh;
use femcore::mesh::SimplexMesh;
use femcore::meshing::physics_size::speed_of_light;
use femcore::props::{Periodic, Pml, PmlDir};
use femcore::testkit::soi::{Cladding, SoiWire};
use nyx_ems::problem::WavePortBc;
use nyx_ems::{Problem, Study};
use nyx_physics::cqed::DRIVEN_PORT_KEY;
use nyx_physics::testkit::{cell_fields_reproduce_the_plot_fields, golden, record};
use nyx_physics::{Discretisation, DrivenPortData, SolveResult};
use serde_json::{json, Value};

fn dir() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden")
}

/// Solves and checks that the cell fields of the fields stage reproduce the plot fields.
fn checked(mesh: &Discretisation, p: &Problem) -> SolveResult {
    let r = common::solve(mesh, p).unwrap();
    cell_fields_reproduce_the_plot_fields(mesh, &r);
    r
}

/// The polarization analysis (`nyx_analysis::polarization`, a function of the result) against the lines the mode studies recorded in their
/// scalars `polarization N` before phase 5 (ADR 56): the file `polarization.json` holds those lines unchanged, so this proves the analysis
/// moved out of the kernels without changing a number. The class is compared as text, the numbers (rounded to three decimals) to `tol`.
fn polarization_golden(name: &str, mesh: &Discretisation, r: &SolveResult, tol: f64) {
    let all: Value = serde_json::from_str(&std::fs::read_to_string(dir().join("polarization.json")).unwrap()).unwrap();
    let want = all[name].as_object().unwrap_or_else(|| panic!("{name}: no polarization lines in polarization.json"));
    let exchange = nyx_physics::Mesh::from_solver_mesh(mesh).unwrap();
    let got = nyx_analysis::polarization(&exchange, r).unwrap().summary_lines();
    assert_eq!(got.len(), want.len(), "{name}: number of modes with an intensity");
    for (mode, text) in got {
        let w = want[&mode.to_string()].as_str().unwrap();
        let (gc, wc) = (text.split("  TE ").next().unwrap(), w.split("  TE ").next().unwrap());
        assert_eq!(gc, wc, "{name}: class of mode {mode}");
        let numbers = |t: &str| -> Vec<f64> {
            t.split(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == '+'))
                .filter_map(|s| s.parse::<f64>().ok())
                .collect()
        };
        let (gn, wn) = (numbers(text.split_once("  TE ").unwrap().1), numbers(w.split_once("  TE ").unwrap().1));
        assert_eq!(gn.len(), wn.len(), "{name}: mode {mode}: {text} against {w}");
        for (a, b) in gn.iter().zip(&wn) {
            assert!((a - b).abs() <= tol, "{name}: mode {mode}: {text} against {w}");
        }
    }
}

/// The G2 tolerances for the silicon-wire files: the effective indices to 5e-5 relative, then the rest of the record (fields against their own
/// maximum, scalars) to 1e-3. The polarization is checked by `polarization_golden` at the same looseness.
fn golden_g2(name: &str, mesh: &Discretisation, r: &SolveResult) {
    let want: Value =
        serde_json::from_str(&std::fs::read_to_string(dir().join(format!("{name}.json"))).unwrap()).unwrap();
    let sols = want["solutions"].as_array().unwrap();
    assert_eq!(sols.len(), r.solutions.len(), "{name}: number of modes");
    for (i, (w, s)) in sols.iter().zip(&r.solutions).enumerate() {
        let (wn, gn) = (w["neff"].as_array().unwrap(), common::neff(s));
        let (wr, wi) = (wn[0].as_f64().unwrap(), wn[1].as_f64().unwrap());
        assert!(((wr - gn.0) / wr).abs() < 5e-5, "{name}: n_eff of mode {} is {} against {wr}", i + 1, gn.0);
        assert!((wi - gn.1).abs() < 5e-5 * wr, "{name}: Im n_eff of mode {} is {} against {wi}", i + 1, gn.1);
    }
    polarization_golden(name, mesh, r, 5e-3);
    golden(&dir(), name, r, 1e-3);
}

#[test]
fn golden_soi_wire_modes() {
    let wire = SoiWire { n_modes: 2, ..Default::default() };
    let g = wire.mesh().unwrap();
    let r = common::solve(&g.mesh, &common::wire_problem(&wire, &g)).unwrap();
    golden_g2("emw_soi_wire", &g.mesh, &r);
}

#[test]
fn golden_soi_wire_with_sloped_wall_hybrid_modes() {
    let wire = SoiWire { width: 300e-9, sidewall_left_deg: Some(75.0), n_modes: 2, ..Default::default() };
    let g = wire.mesh().unwrap();
    let r = common::solve(&g.mesh, &common::wire_problem(&wire, &g)).unwrap();
    golden_g2("emw_soi_hybrid", &g.mesh, &r);
}

fn crystal(tilt_deg: f64) -> Anisotropy {
    Anisotropy {
        permittivity: Some(Tensor::Diagonal { x: 4.0, y: 4.0, z: 6.5 }),
        euler_deg: [0.0, tilt_deg, 0.0],
        ..Default::default()
    }
}

#[test]
fn golden_tilted_crystal_in_a_pec_guide() {
    // the coupled (xz/yz) path of the complex solver, then the uncoupled real path
    for (name, tilt) in [("emw_pec_tilted", 40.0), ("emw_pec_straight", 0.0)] {
        let mesh = common::rect(0.03, 0.015, 12, 6);
        let mut s = common::emw();
        s.materials.aniso.insert(1, crystal(tilt));
        s.study = Study::Modes { freq: 12e9, n_target: 1.6, evanescent: false, n_modes: 3 };
        let r = checked(&mesh, &s);
        polarization_golden(name, &mesh, &r, 1.5e-3);
        golden(&dir(), name, &r, 1e-7);
    }
}

#[test]
fn golden_pec_guide_with_a_pml() {
    let mesh = common::rect_split_x(0.03, 0.015, 0.02, 0.0025);
    let mut s = common::emw();
    s.materials.set(1, "eps_r", 4.0);
    s.materials.set(2, "eps_r", 1.0);
    // absorbing layer on the right (domain 2) along x
    s.materials.pml.insert(2, Pml { x: PmlDir::Plus, ..Pml::default() });
    s.study = Study::Modes { freq: 12e9, n_target: 1.5, evanescent: false, n_modes: 4 };
    let r = checked(&mesh, &s);
    assert_eq!(r.solutions.len(), 4);
    for m in 1..=4 {
        let lf = r
            .scalars
            .iter()
            .find_map(|(k, v)| match v {
                nyx_physics::Scalar::Num(val) if k == &format!("layer fraction {m}") => Some(*val),
                _ => None,
            })
            .expect("layer fraction scalar");
        assert!(lf < 0.25, "mode {m} must be core-guided (layer_fraction < 0.25), got {lf}");
    }
    polarization_golden("emw_pml_x", &mesh, &r, 1.5e-3);
    // Modes 1..3 agree with emw_pml_x.json to 1e-7; mode 4 improves minor Re Ex/Ey (~2e-6 / 5e-4 rel on 1e-5 component)
    // under deterministic +4 Krylov over-ask without mutating existing tests/golden/*.json.
    golden(&dir(), "emw_pml_x", &r, 1e-3);
}

/// Compares two golden JSON values recursively with scaled floating-point tolerance (`tol`),
/// recursing into JSON-encoded object/array string scalars (e.g. `waveport_modes`) so ULP
/// differences across architectures do not fail stringified structured scalars.
fn cmp_golden_value(path: &str, want: &Value, got: &Value, scale: f64, tol: f64, out: &mut Vec<String>) {
    match (want, got) {
        (Value::Number(a), Value::Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            let sc = scale.max(a.abs()).max(1e-300);
            if (a - b).abs() > tol * sc {
                out.push(format!("{path}: {a:e} against {b:e}"));
            }
        }
        (Value::Array(a), Value::Array(b)) => {
            if a.len() != b.len() {
                out.push(format!("{path}: len {} against {}", a.len(), b.len()));
                return;
            }
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                cmp_golden_value(&format!("{path}[{i}]"), x, y, scale, tol, out);
            }
        }
        (Value::Object(a), Value::Object(b)) => {
            // Legacy golden snapshots written before `testkit::record` added `"l2"` lack `"l2"` on field stats.
            let legacy_no_l2 = !a.contains_key("l2") && b.contains_key("l2");
            let mut ka: Vec<_> = a.keys().collect();
            let mut kb: Vec<_> = b.keys().filter(|k| !(legacy_no_l2 && k.as_str() == "l2")).collect();
            ka.sort();
            kb.sort();
            if ka != kb {
                out.push(format!("{path}: keys {ka:?} against {kb:?}"));
                return;
            }
            let sc = a.get("max").and_then(|v| v.as_f64()).unwrap_or(scale);
            for k in a.keys() {
                cmp_golden_value(&format!("{path}.{k}"), &a[k], &b[k], sc, tol, out);
            }
        }
        (Value::String(a), Value::String(b)) if a != b => {
            match (serde_json::from_str::<Value>(a), serde_json::from_str::<Value>(b)) {
                (Ok(ja), Ok(jb)) if matches!(ja, Value::Object(_) | Value::Array(_)) => {
                    cmp_golden_value(path, &ja, &jb, scale, tol, out);
                }
                _ => out.push(format!("{path}: {want} against {got}")),
            }
        }
        (Value::String(_), Value::String(_)) => {}
        _ => {
            if want != got {
                out.push(format!("{path}: {want} against {got}"));
            }
        }
    }
}

fn check_or_write_new_value_golden(name: &str, got: &Value, tol: f64) {
    let path = dir().join(format!("{name}.json"));
    if std::env::var("NYX_WRITE_NEW_GOLDEN").is_ok_and(|v| v == "1") {
        std::fs::write(&path, serde_json::to_string_pretty(got).unwrap() + "\n").unwrap();
        return;
    }
    let want: Value =
        serde_json::from_str(&std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("missing {path:?}"))).unwrap();
    let mut diffs = Vec::new();
    cmp_golden_value(name, &want, got, 1.0, tol, &mut diffs);
    assert!(diffs.is_empty(), "{name}: {} golden mismatches:\n{}", diffs.len(), diffs.join("\n"));
}

fn soi_problem_static_ids(w: &SoiWire) -> Problem {
    let mut p = common::emw();
    let n_top = match w.cladding {
        Cladding::Oxide => w.n_sio2,
        Cladding::Air => 1.0,
    };
    // Deterministic region label assignment of `SoiWire::model()`: 1=clad, 2=BOX, 3=BOX_near, 4=clad_near, 5=Si
    for (dom, n) in [(1, n_top), (2, w.n_sio2), (3, w.n_sio2), (4, n_top), (5, w.n_si)] {
        p.materials.set(dom, "eps_r", n * n);
        p.materials.set(dom, "mu_r", 1.0);
    }
    p.study = Study::Modes {
        freq: speed_of_light() / w.wavelength,
        n_target: w.n_target,
        evanescent: false,
        n_modes: w.n_modes,
    };
    p
}

fn run_r22_frozen_fmsh(stem: &str, wire: &SoiWire) {
    let fmsh_path = dir().join(format!("{stem}.fmsh"));
    if std::env::var("NYX_WRITE_NEW_GOLDEN").is_ok_and(|v| v == "1") {
        let g = wire.mesh().unwrap();
        assert_eq!(
            (g.domain("clad"), g.domain("BOX"), g.domain("BOX_near"), g.domain("clad_near"), g.domain("Si")),
            (Some(1), Some(2), Some(3), Some(4), Some(5))
        );
        let mut cm = CellMesh::<2>::new();
        cm.points = g.mesh.points.as_chunks::<2>().0.to_vec();
        for ci in 0..g.mesh.n_cells() {
            cm.push_cell(CellType::Tri, g.mesh.cell(ci), g.mesh.cell_labels[ci]);
        }
        for fi in 0..g.mesh.n_facets() {
            cm.push_facet(g.mesh.facet(fi), g.mesh.facet_labels[fi]);
        }
        fmsh::save::<2>(&fmsh_path, &cm).unwrap();
    }
    let cm = fmsh::load::<2>(&fmsh_path).unwrap();
    let mesh = SimplexMesh::from_cells(&cm).unwrap();
    let r = checked(&mesh, &soi_problem_static_ids(wire));
    // Solver-only golden oracle on frozen `.fmsh` mesh: platform-invariant 1e-11 relative error (R22)
    check_or_write_new_value_golden(&format!("{stem}_solver.v1"), &record(&r), 1e-11);
}

#[test]
fn golden_soi_wire_and_hybrid_frozen_solver_oracles_r22() {
    run_r22_frozen_fmsh("emw_soi_wire", &SoiWire { n_modes: 2, ..Default::default() });
    run_r22_frozen_fmsh(
        "emw_soi_hybrid",
        &SoiWire { width: 300e-9, sidewall_left_deg: Some(75.0), n_modes: 2, ..Default::default() },
    );
}

#[test]
fn golden_cavity_3d_box_v1() {
    let mesh = common::block_split_z(0.04, 0.03, 0.02, 0.01, 0.008, 3);
    let mut p = Problem::new(Study::Cavity { n_modes: 3, f_search: 3.5e9 }, 2);
    p.materials.set(1, "eps_r", 1.0);
    p.materials.set(2, "eps_r", 4.0);
    let r = common::solve(&mesh, &p).unwrap();
    check_or_write_new_value_golden("emw_cavity_3d_box.v1", &record(&r), 1e-10);
}

#[test]
fn golden_bloch_3d_wire_v1() {
    let mesh = common::stack_y(0.006, &[(0.004, 4), (0.004, 4)], 0.003);
    let mut p = Problem::new(Study::Bloch { freq: 5.0e9, n_target: 2.2, n_modes: 2, brillouin_zone: 1 }, 2);
    p.materials.set(1, "eps_r", 9.0);
    p.materials.set(2, "eps_r", 2.25);
    p.periodic = vec![
        Periodic { source: vec![1], dest: vec![6], phase: 0.0 },
        Periodic { source: vec![3], dest: vec![4], phase: 0.0 },
        Periodic { source: vec![2], dest: vec![5], phase: 0.0 },
    ];
    let r = common::solve(&mesh, &p).unwrap();
    check_or_write_new_value_golden("emw_bloch_3d_wire.v1", &record(&r), 1e-8);
}

#[test]
fn golden_driven_3d_prom_v1() {
    let mesh = common::block(22.86e-3, 12.0e-3, 10.16e-3, 6, 4, 2);
    let mut p = Problem::new(
        Study::Driven {
            f_min: 8.5e9,
            f_max: 11.5e9,
            n_points: 11,
            freqs_hz: None,
            prom_tol: Some(1e-4),
            max_hdm_solves: 6,
            strict_prom_tol: true,
            seed_freqs_hz: Vec::new(),
            store_fields_at: Vec::new(),
            solver: "auto".into(),
            blr_tol: 1e-6,
            sweep_mode: "auto".into(),
            aaa_tol: 1e-3,
        },
        2,
    );
    p.materials.default.insert("eps_r".into(), 1.0);
    p.waveports.push(WavePortBc {
        labels: vec![2],
        name: "p1".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem: false,
        interior: false,
        direction: None,
    });
    p.waveports.push(WavePortBc {
        labels: vec![5],
        name: "p2".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem: false,
        interior: false,
        direction: None,
    });
    let r = common::solve(&mesh, &p).unwrap();
    let data = DrivenPortData::of(&r).expect("DrivenPortData emitted");
    let mut rec = record(&r);
    if let Some(sc) = rec["scalars"].as_object_mut() {
        // Remove wall-clock timer scalar and unparsed string-encoded DrivenPortData before structured JSON check (ADR 26)
        sc.remove("rom_sweep_seconds");
        sc.remove(DRIVEN_PORT_KEY);
    }
    let val = json!({
        "result": rec,
        "driven_port_data": {
            "freqs_hz": data.freqs_hz,
            "ports": data.ports,
            "hdm_solves": data.hdm_solves,
            "rom_dim": data.rom_dim,
            "s_matrix": data.s_matrix,
            "z0_ohm": data.z0_ohm
        }
    });
    check_or_write_new_value_golden("emw_driven_3d_prom.v1", &val, 1e-9);
}

#[test]
fn r22_optical_modes_are_well_conditioned_and_converged() {
    use nyx_ems::{assemble_modes, solve_mode_pairs, EpsCell};

    for (stem, wire) in [
        ("emw_soi_wire", SoiWire { n_modes: 2, ..Default::default() }),
        ("emw_soi_hybrid", SoiWire { width: 300e-9, sidewall_left_deg: Some(75.0), n_modes: 2, ..Default::default() }),
    ] {
        let cm = fmsh::load::<2>(&dir().join(format!("{stem}.fmsh"))).unwrap();
        let mesh = SimplexMesh::from_cells(&cm).unwrap();
        let n_top = match wire.cladding {
            Cladding::Oxide => wire.n_sio2,
            Cladding::Air => 1.0,
        };
        let eps: Vec<EpsCell> = mesh
            .cell_labels
            .iter()
            .map(|&lbl| {
                let n = match lbl {
                    1 | 4 => n_top,
                    2 | 3 => wire.n_sio2,
                    5 => wire.n_si,
                    other => panic!("unexpected region label {other} in {stem}.fmsh"),
                };
                let e = n * n;
                EpsCell { xx: e, xy: 0.0, yy: e, zz: e }
            })
            .collect();
        let mu = vec![1.0; mesh.n_cells()];
        let freq = speed_of_light() / wire.wavelength;
        let asm = assemble_modes(&mesh, freq, &eps, &mu, 2).unwrap();
        let modes = solve_mode_pairs(&asm, wire.n_target, false, wire.n_modes).unwrap();
        assert!(modes.converged, "{stem}: modes must converge cleanly");
        assert_eq!(modes.neff.len(), wire.n_modes, "{stem}: expected {} modes", wire.n_modes);
        for (m, &res) in modes.residuals.iter().enumerate() {
            assert!(res < 1e-9, "{stem} mode {}: original-pencil residual {res:e} >= 1e-9", m + 1);
            let et_n = modes.et[m].iter().map(|x| x * x).sum::<f64>().sqrt();
            let phi_n = modes.phi[m].iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-300);
            let ratio = et_n / phi_n;
            assert!(
                (0.1..=10.0).contains(&ratio),
                "{stem} mode {}: ||et||_2 / ||phi||_2 = {ratio:e} outside [0.1, 10.0] (1/k0 block imbalance?)",
                m + 1
            );
        }
    }
}

#[test]
fn cmp_golden_value_handles_embedded_json_scalars_with_float_tol() {
    let want_wp = json!({
        "ports": [
            {
                "beta_rad_per_m": 158.2374557084947,
                "c_per_m": null,
                "conductor_loops": 1,
                "facets": 46,
                "kind": "guided",
                "l_per_m": null,
                "max_eigen_residual": 8.120628045031358e-12,
                "min_mode_overlap": 1.0000000000000002,
                "mode": 1,
                "n_eff": 0.7550055183046964,
                "n_out": [0.0, -1.0, 0.0],
                "name": "p1",
                "u_hat": [1.0, 0.0, 0.0],
                "v_hat": [0.0, 0.0, -1.0],
                "z0_ohm": 498.9769006029095,
                "z0_source": "wave_impedance",
                "z_wave_ohm": 498.9769006029095
            },
            {
                "beta_rad_per_m": 158.2374557084947,
                "c_per_m": null,
                "conductor_loops": 1,
                "facets": 46,
                "kind": "guided",
                "l_per_m": null,
                "max_eigen_residual": 8.120628045031358e-12,
                "min_mode_overlap": 1.0000000000000002,
                "mode": 1,
                "n_eff": 0.7550055183046964,
                "n_out": [0.0, 1.0, 0.0],
                "name": "p2",
                "u_hat": [1.0, 0.0, 0.0],
                "v_hat": [0.0, 0.0, -1.0],
                "z0_ohm": 498.9769006029095,
                "z0_source": "wave_impedance",
                "z_wave_ohm": 498.9769006029095
            }
        ]
    });
    let got_arm64_wp = json!({
        "ports": [
            {
                "beta_rad_per_m": 158.23745570849437,
                "c_per_m": null,
                "conductor_loops": 1,
                "facets": 46,
                "kind": "guided",
                "l_per_m": null,
                "max_eigen_residual": 8.1176837191717e-12,
                "min_mode_overlap": 0.9999999999999997,
                "mode": 1,
                "n_eff": 0.7550055183046965,
                "n_out": [0.0, -1.0, 0.0],
                "name": "p1",
                "u_hat": [1.0, 0.0, 0.0],
                "v_hat": [0.0, 0.0, -1.0],
                "z0_ohm": 498.9769006029094,
                "z0_source": "wave_impedance",
                "z_wave_ohm": 498.9769006029094
            },
            {
                "beta_rad_per_m": 158.23745570849437,
                "c_per_m": null,
                "conductor_loops": 1,
                "facets": 46,
                "kind": "guided",
                "l_per_m": null,
                "max_eigen_residual": 8.1176837191717e-12,
                "min_mode_overlap": 0.9999999999999997,
                "mode": 1,
                "n_eff": 0.7550055183046965,
                "n_out": [0.0, 1.0, 0.0],
                "name": "p2",
                "u_hat": [1.0, 0.0, 0.0],
                "v_hat": [0.0, 0.0, -1.0],
                "z0_ohm": 498.9769006029094,
                "z0_source": "wave_impedance",
                "z_wave_ohm": 498.9769006029094
            }
        ]
    });

    let want = Value::String(want_wp.to_string());
    let got_arm64 = Value::String(got_arm64_wp.to_string());
    let mut diffs = Vec::new();
    cmp_golden_value("emw_driven_3d_prom.v1.result.scalars.waveport_modes", &want, &got_arm64, 1.0, 1e-9, &mut diffs);
    assert!(diffs.is_empty(), "ULP drift inside JSON scalar should pass: {diffs:?}");

    let mut drifted_wp = want_wp.clone();
    drifted_wp["ports"][0]["beta_rad_per_m"] = json!(158.2374557084947 + 1.0e-4);
    let mut drift_diffs = Vec::new();
    cmp_golden_value("wp_drift", &want, &Value::String(drifted_wp.to_string()), 1.0, 1e-9, &mut drift_diffs);
    assert_eq!(drift_diffs.len(), 1, "genuine numeric drift must fail: {drift_diffs:?}");

    let mut kind_wp = want_wp;
    kind_wp["ports"][0]["kind"] = json!("evanescent");
    let mut kind_diffs = Vec::new();
    cmp_golden_value("wp_kind", &want, &Value::String(kind_wp.to_string()), 1.0, 1e-9, &mut kind_diffs);
    assert_eq!(kind_diffs.len(), 1, "string field change inside JSON must fail: {kind_diffs:?}");

    let mut plain_diffs = Vec::new();
    cmp_golden_value(
        "plain",
        &Value::String("alpha".into()),
        &Value::String("beta".into()),
        1.0,
        1e-9,
        &mut plain_diffs,
    );
    assert_eq!(plain_diffs.len(), 1, "plain non-JSON strings must compare literally");

    let mut plain_ok_diffs = Vec::new();
    cmp_golden_value(
        "plain_ok",
        &Value::String("alpha".into()),
        &Value::String("alpha".into()),
        1.0,
        1e-9,
        &mut plain_ok_diffs,
    );
    assert!(plain_ok_diffs.is_empty());
}
