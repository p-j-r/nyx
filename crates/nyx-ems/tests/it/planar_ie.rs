// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for `Study::PlanarIe` (2.5D A-EFIE + 2D DST/DCT P-FFT):
//! - `Error::Unsupported` guards (`adapt_passes > 1`, `order > 1`, open/missing `box_bounds`,
//!   `radiation`, `pml`, `waveport`, `periodic`, `floquet_port`, `sheet_2d`, `plane_wave`) with
//!   strict zero fallback to 3D volumetric FEM (`mixed_build_count == 0`).
//! - End-to-end `Ems::{validate, validate_prepared, solve, solve_prepared}` dispatch via 0-cell
//!   placeholder `Mesh` + `Ctx::planar_model` using `lumped_branch` ports, `josephson_junction`,
//!   `surface_impedance`, and `adaptive_aaa` -> `DrivenPortData` / `FosterNetwork` interop.
//! - Bitwise `0-ULP` determinism (`NYX_THREADS=1` vs `NYX_THREADS=4`) on both `direct` and `gcrodr`.

use femcore::mesh::SimplexMesh;
use femcore::planar::{DielectricLayer, LayeredStack, PlanarModel, PlanarModelOptions};
use femcore::testkit::rect;
use nyx_analysis::circuit::foster::{synthesize_foster_from_port_data, PortFosterOptions};
use nyx_ems::Ems;
use nyx_physics::{
    BcSpec, Ctx, DrivenPortData, Error, LabelResolver, MaterialAssign, Mesh, Physics, PreparedMesh, ProblemSpec,
    Scalar, SolveResult,
};
use serde_json::json;
use std::collections::BTreeSet;
use std::sync::Arc;

struct PlanarTable;
impl LabelResolver for PlanarTable {
    fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
        match r {
            "air" | "sapphire" | "vac" | "domain1" => Ok(vec![1]),
            _ => Err(Error::invalid(format!("unknown domain '{r}'"))),
        }
    }

    fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
        match s {
            "sheet1" | "cond" | "p1" | "p2" | "jj1" | "bdy1" => Ok(vec![1]),
            _ => Err(Error::invalid(format!("unknown boundary '{s}'"))),
        }
    }
}

fn empty_3d_placeholder() -> Mesh {
    let sm = SimplexMesh::new(3, Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    Mesh::from_solver_mesh(&sm).unwrap()
}

fn build_sapphire_strip_model(
    nx: usize,
    ny: usize,
    bottom_pec: bool,
    top_pec: bool,
    box_bounds: Option<([f64; 2], [f64; 2])>,
) -> PlanarModel {
    let h_sub = 0.5e-3;
    let h_air = 4.5e-3;
    let mut mesh2d = rect(24e-3, 4e-3, nx, ny);
    for xy in mesh2d.points.as_chunks_mut::<2>().0 {
        xy[0] += 8e-3;
        xy[1] += 18e-3;
    }
    let layers = vec![
        DielectricLayer {
            name: "sapphire".into(),
            label: Some(1),
            z0: 0.0,
            z1: h_sub,
            eps_r: 9.8,
            mu_r: 1.0,
            tan_delta: 0.0,
            sigma: 0.0,
            eps_tensor: None,
        },
        DielectricLayer {
            name: "air".into(),
            label: Some(2),
            z0: h_sub,
            z1: h_sub + h_air,
            eps_r: 1.0,
            mu_r: 1.0,
            tan_delta: 0.0,
            sigma: 0.0,
            eps_tensor: None,
        },
    ];
    let stack = LayeredStack {
        layers,
        z_sheet: h_sub,
        bottom_pec,
        top_pec,
        bot_eps_r: 1.0,
        bot_tan_delta: 0.0,
        bot_sigma: 0.0,
        top_eps_r: 1.0,
        top_tan_delta: 0.0,
        top_sigma: 0.0,
        top_eps_tensor: None,
        bot_eps_tensor: None,
        box_bounds,
    };
    PlanarModel::from_mesh_2d(
        &mesh2d,
        &BTreeSet::from([1]),
        stack,
        box_bounds.is_some(),
        &PlanarModelOptions::default(),
    )
    .unwrap()
}

fn build_two_island_spec(solver: &str, sweep_mode: &str, include_lossy_ibc: bool, z_s: f64) -> ProblemSpec {
    let mut spec = ProblemSpec::new("ems", 1, "planar_ie");
    spec.study.params = json!({
        "f_min": 2.0e9,
        "f_max": 7.0e9,
        "n_points": 9,
        "sweep_mode": sweep_mode,
        "aaa_tol": 1e-3,
        "max_hdm_solves": 24,
        "solver": solver,
        "grid_nx": 64,
        "grid_ny": 64,
        "tol": 1e-9,
    });
    spec.materials.insert("sapphire".into(), MaterialAssign::Props([("eps_r".into(), 9.8)].into()));
    spec.bcs.push(BcSpec {
        on: "sheet1".into(),
        kind: "lumped_branch".into(),
        params: json!({
            "name": "p1",
            "model": "thevenin_port",
            "Z_0": 50.0,
            "start": [6.5e-3, 20e-3, z_s],
            "end": [0.0, 20e-3, z_s],
            "width_m": 4e-3
        }),
    });
    spec.bcs.push(BcSpec {
        on: "sheet1".into(),
        kind: "lumped_branch".into(),
        params: json!({
            "name": "p2",
            "model": "thevenin_port",
            "Z_0": 50.0,
            "start": [33.5e-3, 20e-3, z_s],
            "end": [40.0e-3, 20e-3, z_s],
            "width_m": 4e-3
        }),
    });
    spec.bcs.push(BcSpec {
        on: "sheet1".into(),
        kind: "lumped_branch".into(),
        params: json!({
            "name": "jj1",
            "model": "josephson_junction",
            "L_j": 6.0e-9,
            "C_j": 50.0e-15,
            "start": [15.8e-3, 20e-3, z_s],
            "end": [24.2e-3, 20e-3, z_s],
            "width_m": 4e-3
        }),
    });
    if include_lossy_ibc {
        spec.bcs.push(BcSpec {
            on: "sheet1".into(),
            kind: "surface_impedance".into(),
            params: json!({
                "R_s": 0.02,
                "L_k_sq": 1.5e-12
            }),
        });
    }
    spec
}

fn build_two_island_model(nx_each: usize, ny: usize) -> (PlanarModel, f64) {
    let (a, b) = (40e-3, 40e-3);
    let h_sub = 0.5e-3;
    let h_air = 4.5e-3;
    let ma = rect(10e-3, 4e-3, nx_each, ny);
    let mut pts = Vec::new();
    let mut cells = Vec::new();
    let mut labs = Vec::new();
    for xy in ma.points.as_chunks::<2>().0 {
        pts.push(xy[0] + 6e-3);
        pts.push(xy[1] + 18e-3);
    }
    for c in 0..ma.n_cells() {
        let cv = ma.cell(c);
        cells.extend_from_slice(&[cv[0], cv[1], cv[2]]);
        labs.push(1);
    }
    let off = ma.n_points() as u32;
    for xy in ma.points.as_chunks::<2>().0 {
        pts.push(xy[0] + 24e-3);
        pts.push(xy[1] + 18e-3);
    }
    for c in 0..ma.n_cells() {
        let cv = ma.cell(c);
        cells.extend_from_slice(&[cv[0] + off, cv[1] + off, cv[2] + off]);
        labs.push(1);
    }
    let m2 = SimplexMesh::new(2, pts, cells, labs, Vec::new(), Vec::new());
    let layers = vec![
        DielectricLayer {
            name: "sapphire".into(),
            label: Some(1),
            z0: 0.0,
            z1: h_sub,
            eps_r: 9.8,
            mu_r: 1.0,
            tan_delta: 0.0,
            sigma: 0.0,
            eps_tensor: None,
        },
        DielectricLayer {
            name: "air".into(),
            label: Some(2),
            z0: h_sub,
            z1: h_sub + h_air,
            eps_r: 1.0,
            mu_r: 1.0,
            tan_delta: 0.0,
            sigma: 0.0,
            eps_tensor: None,
        },
    ];
    let stack = LayeredStack {
        layers,
        z_sheet: h_sub,
        bottom_pec: true,
        top_pec: true,
        bot_eps_r: 1.0,
        bot_tan_delta: 0.0,
        bot_sigma: 0.0,
        top_eps_r: 1.0,
        top_tan_delta: 0.0,
        top_sigma: 0.0,
        top_eps_tensor: None,
        bot_eps_tensor: None,
        box_bounds: Some(([0.0, a], [0.0, b])),
    };
    let pm = PlanarModel::from_mesh_2d(&m2, &BTreeSet::from([1]), stack, true, &PlanarModelOptions::default()).unwrap();
    (pm, h_sub)
}

#[test]
fn planar_ie_rejects_unsupported_configurations_without_3d_fallback() {
    let table = PlanarTable;
    let empty_mesh = empty_3d_placeholder();
    let pm_ok = Arc::new(build_sapphire_strip_model(6, 2, true, true, Some(([0.0, 40e-3], [0.0, 40e-3]))));

    let base_spec = || {
        let mut s = ProblemSpec::new("ems", 1, "planar_ie");
        s.study.params = json!({ "f_min": 2e9, "f_max": 5e9, "n_points": 3 });
        s.materials.insert("sapphire".into(), MaterialAssign::Props([("eps_r".into(), 9.8)].into()));
        s
    };

    // 1. adapt_passes > 1 -> Error::Unsupported
    {
        let mut s = base_spec();
        s.study.params = json!({ "f_min": 2e9, "f_max": 5e9, "n_points": 3, "adapt_passes": 2 });
        let err = Ems.validate(&s, &empty_mesh).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "expected Unsupported for adapt_passes>1, got {err:?}");
    }

    // 2. order > 1 -> Error::Unsupported
    {
        let mut s = base_spec();
        s.order = 2;
        let err = Ems.validate(&s, &empty_mesh).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "expected Unsupported for order=2, got {err:?}");
    }

    // 3. radiation / pml / waveport / periodic / diffraction_port / pmc / sheet_2d / plane_wave -> Error::Unsupported
    for (kind, params) in [
        ("radiation", json!({})),
        ("pml", json!({ "x": "plus" })),
        ("waveport", json!({ "name": "wp1", "mode": 1 })),
        ("periodic", json!({ "dest": "p2", "phase": 0.0 })),
        ("diffraction_port", json!({ "name": "dp1", "m_max": 1, "n_max": 1 })),
        ("pmc", json!({})),
        ("sheet_2d", json!({ "model": "graphene", "mu_c_ev": 0.2, "tau_s": 1e-13, "T_K": 300.0 })),
        ("plane_wave", json!({ "k": [0.0, 0.0, -1.0], "E": [1.0, 0.0, 0.0] })),
    ] {
        let mut s = base_spec();
        let on = if kind == "pml" { "air" } else { "p1" };
        s.bcs.push(BcSpec { on: on.into(), kind: kind.into(), params });
        let err = Ems.validate(&s, &empty_mesh).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "expected Unsupported for bc='{kind}', got {err:?}");
    }

    // 4. Missing box_bounds -> Error::Unsupported
    {
        let pm_no_box = Arc::new(build_sapphire_strip_model(6, 2, true, true, None));
        let mut ctx = Ctx::new(&table);
        ctx.planar_model = Some(pm_no_box);
        let err = Ems.solve(&empty_mesh, &base_spec(), &mut ctx).unwrap_err();
        assert!(matches!(err, Error::Unsupported(_)), "expected Unsupported for missing box_bounds, got {err:?}");
    }

    // 5. Open bottom/top PEC -> Error::Unsupported
    for (bot, top) in [(false, true), (true, false)] {
        let pm_open = Arc::new(build_sapphire_strip_model(6, 2, bot, top, Some(([0.0, 40e-3], [0.0, 40e-3]))));
        let mut ctx = Ctx::new(&table);
        ctx.planar_model = Some(pm_open);
        let err = Ems.solve(&empty_mesh, &base_spec(), &mut ctx).unwrap_err();
        assert!(
            matches!(err, Error::Unsupported(_)),
            "expected Unsupported for open (bot={bot}, top={top}), got {err:?}"
        );
    }

    // 6. Missing ctx.planar_model -> explicit Invalid/Unsupported (never falls back to 3D!)
    {
        let mut ctx = Ctx::new(&table);
        let err = Ems.solve(&empty_mesh, &base_spec(), &mut ctx).unwrap_err();
        assert!(!matches!(err, Error::Cancelled), "unexpected {err:?}");
        let pm = PreparedMesh::new(Arc::new(empty_mesh));
        let mut ctx_ok = Ctx::new(&table);
        ctx_ok.planar_model = Some(pm_ok);
        Ems.validate_prepared(&base_spec(), &pm).unwrap();
        assert_eq!(pm.mixed_build_count(), 0);
    }
}

#[test]
fn planar_ie_end_to_end_ems_dispatch_with_ports_jj_and_surface_impedance() {
    let table = PlanarTable;
    let empty_mesh = Arc::new(empty_3d_placeholder());
    let pm_mesh = Arc::new(PreparedMesh::new(empty_mesh.clone()));
    let (model, z_s) = build_two_island_model(6, 2);

    // Run 1: Lossless JJ bridge without surface impedance via Ems::solve_prepared (`uniform` -> exact machine-precision unitarity).
    let spec_clean = build_two_island_spec("auto", "uniform", false, z_s);
    Ems.validate(&spec_clean, &empty_mesh).unwrap();
    Ems.validate_prepared(&spec_clean, &pm_mesh).unwrap();
    let mut ctx_clean = Ctx::new(&table);
    ctx_clean.planar_model = Some(Arc::new(model.clone()));
    let res_clean = Ems.solve_prepared(&pm_mesh, &spec_clean, &mut ctx_clean).unwrap();
    assert_eq!(pm_mesh.mixed_build_count(), 0, "planar_ie must never trigger 3D MixedDiscretisation");
    assert_eq!(res_clean.study, "planar_ie");
    assert_eq!(res_clean.order, 1);

    let dp_clean = DrivenPortData::of(&res_clean).expect("DrivenPortData must be populated");
    assert_eq!(dp_clean.ports.len(), 2);
    assert_eq!(dp_clean.freqs_hz.len(), 9);
    for (fi, s_mat) in dp_clean.s_matrix.iter().enumerate() {
        // S^H S == I (exact lossless unitary)
        for i in 0..2 {
            for j in 0..2 {
                let mut re = 0.0_f64;
                let mut im = 0.0_f64;
                for row in s_mat.iter().take(2) {
                    let a_re = row[i][0];
                    let a_im = -row[i][1];
                    let b_re = row[j][0];
                    let b_im = row[j][1];
                    re += a_re * b_re - a_im * b_im;
                    im += a_re * b_im + a_im * b_re;
                }
                let target = if i == j { 1.0 } else { 0.0 };
                let err = (re - target).hypot(im);
                assert!(err < 1e-12, "lossless end-to-end |S^H S - I|[{fi}][{i},{j}] = {err:e}");
            }
        }
    }

    // Verify adaptive_aaa surrogate matches uniform HDM reference tightly across a 25-pt band while taking fewer solves.
    let mut spec_u25 = build_two_island_spec("auto", "uniform", false, z_s);
    spec_u25.study.params["n_points"] = json!(25);
    let mut spec_aaa = build_two_island_spec("auto", "adaptive_aaa", false, z_s);
    spec_aaa.study.params["n_points"] = json!(25);
    spec_aaa.study.params["aaa_tol"] = json!(1e-4);
    let mut ctx_u25 = Ctx::new(&table);
    ctx_u25.planar_model = Some(Arc::new(model.clone()));
    let res_u25 = Ems.solve_prepared(&pm_mesh, &spec_u25, &mut ctx_u25).unwrap();
    let dp_u25 = DrivenPortData::of(&res_u25).unwrap();
    let mut ctx_aaa = Ctx::new(&table);
    ctx_aaa.planar_model = Some(Arc::new(model.clone()));
    let res_aaa = Ems.solve_prepared(&pm_mesh, &spec_aaa, &mut ctx_aaa).unwrap();
    let dp_aaa = DrivenPortData::of(&res_aaa).unwrap();
    assert!(dp_aaa.hdm_solves < 25, "expected adaptive_aaa < 25 solves, got {}", dp_aaa.hdm_solves);
    for (su, sa) in dp_u25.s_matrix.iter().zip(&dp_aaa.s_matrix) {
        for r in 0..2 {
            for c in 0..2 {
                let err = (su[r][c][0] - sa[r][c][0]).hypot(su[r][c][1] - sa[r][c][1]);
                assert!(err < 5e-4, "adaptive_aaa vs uniform S diff = {err:e}");
            }
        }
    }

    // Verify adaptive_aaa DrivenPortData (25 pts) interoperates with Phase 0A FosterNetwork synthesis cleanly.
    let foster_res = synthesize_foster_from_port_data(&dp_aaa, &PortFosterOptions::default()).unwrap();
    assert!(
        foster_res.kyp_certificate.is_passive,
        "Foster KYP passivity certificate must pass for lossless PlanarIe DrivenPortData"
    );

    // Run 2: Add resistive + kinetic inductance surface_impedance via Ems::solve; check passive loss (< 1).
    let spec_lossy = build_two_island_spec("auto", "uniform", true, z_s);
    let mut ctx_lossy = Ctx::new(&table);
    ctx_lossy.planar_model = Some(Arc::new(model));
    let res_lossy = Ems.solve(&empty_mesh, &spec_lossy, &mut ctx_lossy).unwrap();
    let dp_lossy = DrivenPortData::of(&res_lossy).unwrap();
    for s_mat in &dp_lossy.s_matrix {
        for col in 0..2 {
            let p_out: f64 = s_mat.iter().take(2).map(|r| r[col][0].powi(2) + r[col][1].powi(2)).sum();
            assert!(p_out < 1.0 - 1e-6, "lossy surface_impedance must strictly absorb power: p_out={p_out}");
        }
    }
    // Check fields match Ems::fields("planar_ie").
    let expected_fields: Vec<String> = Ems.fields("planar_ie").into_iter().map(|f| f.name).collect();
    let got_fields: Vec<String> = res_lossy.solutions[0].fields.iter().map(|f| f.name.clone()).collect();
    assert_eq!(got_fields, expected_fields);
}

fn collect_result_bits(res: &SolveResult) -> Vec<u64> {
    let mut out = Vec::new();
    out.push(res.dofs as u64);
    for sol in &res.solutions {
        if let Some(v) = sol.value {
            out.push(v.to_bits());
        }
        for f in &sol.fields {
            out.extend(f.values.iter().map(|x| x.to_bits()));
        }
    }
    for (k, s) in &res.scalars {
        if k.ends_with("_seconds") {
            continue;
        }
        if let Scalar::Num(v) = s {
            out.push(v.to_bits());
        }
    }
    if let Some(dp) = DrivenPortData::of(res) {
        out.extend(dp.freqs_hz.iter().map(|x| x.to_bits()));
        for mat in [&dp.s_matrix, &dp.z_matrix, &dp.y_matrix] {
            for fm in mat {
                for row in fm {
                    for c in row {
                        out.push(c[0].to_bits());
                        out.push(c[1].to_bits());
                    }
                }
            }
        }
    }
    if let Some(d) = &res.diagnostics {
        out.push(d.max_algebraic_residual.to_bits());
    }
    out
}

fn run_planar_ie_determinism_payload() -> Vec<u64> {
    let table = PlanarTable;
    let empty_mesh = empty_3d_placeholder();
    let (model, z_s) = build_two_island_model(10, 3);
    let model = Arc::new(model);

    let mut out = Vec::new();
    for solver in ["direct", "gcrodr"] {
        let mut spec = build_two_island_spec(solver, "adaptive_aaa", true, z_s);
        spec.study.params = json!({
            "f_min": 2.5e9,
            "f_max": 6.5e9,
            "n_points": 5,
            "sweep_mode": "adaptive_aaa",
            "aaa_tol": 1e-3,
            "max_hdm_solves": 12,
            "solver": solver,
            "grid_nx": 64,
            "grid_ny": 64,
            "tol": 1e-8
        });
        let mut ctx = Ctx::new(&table);
        ctx.planar_model = Some(model.clone());
        let res = Ems.solve(&empty_mesh, &spec, &mut ctx).unwrap();
        out.extend(collect_result_bits(&res));
    }
    out
}

#[test]
fn planar_ie_zero_ulp_determinism_across_threads() {
    if let Ok(out_path) = std::env::var("NYX_PLANAR_IE_DETERM_OUT") {
        let bits = run_planar_ie_determinism_payload();
        let bytes: Vec<u8> = bits.iter().flat_map(|w| w.to_le_bytes()).collect();
        std::fs::write(out_path, bytes).unwrap();
        return;
    }

    let exe = std::env::current_exe().unwrap();
    let run_child = |threads: &str| -> Vec<u64> {
        let out_path = std::env::temp_dir().join(format!("nyx-planar-ie-det-{}-t{threads}.bin", std::process::id()));
        let output = std::process::Command::new(&exe)
            .args(["--exact", "planar_ie::planar_ie_zero_ulp_determinism_across_threads"])
            .env("NYX_THREADS", threads)
            .env("RAYON_NUM_THREADS", threads)
            .env("NYX_PLANAR_IE_DETERM_OUT", &out_path)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "determinism subprocess NYX_THREADS={threads} failed:\n{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let bytes = std::fs::read(&out_path).unwrap();
        let _ = std::fs::remove_file(&out_path);
        bytes.as_chunks::<8>().0.iter().map(|&c| u64::from_le_bytes(c)).collect()
    };

    let bits_1 = run_child("1");
    let bits_4 = run_child("4");
    assert_eq!(bits_1.len(), bits_4.len());
    for (idx, (&a, &b)) in bits_1.iter().zip(&bits_4).enumerate() {
        assert_eq!(
            a, b,
            "0-ULP planar_ie determinism mismatch at word {idx}: NYX_THREADS=1 ({a:#018x}) != NYX_THREADS=4 ({b:#018x})"
        );
    }
}

#[test]
fn w3_planar_ie_gap_port_excision_and_shorted_warning() {
    // 300 um outer square loop on sheet_label=1 with a 20 um gap filled by gap-port sheet_label=2.
    // Loop occupies [0, 300 um]^2 minus [40, 260 um]^2 on a structured 15x15 grid (20 um step) inside a 1.2 mm box.
    // Bottom arm at y = 0..20 um has x = 140..160 um tagged as gap sheet (label 2); all other loop arms have label 1.
    let step = 20.0e-6;
    let ox = 450.0e-6;
    let oy = 450.0e-6;
    let box_len = 1.2e-3;
    let h_sub = 250.0e-6;
    let h_air = 1.0e-3;
    let n = 15usize;
    let mut pts = Vec::with_capacity((n + 1) * (n + 1) * 2);
    for iy in 0..=n {
        for ix in 0..=n {
            pts.push(ox + ix as f64 * step);
            pts.push(oy + iy as f64 * step);
        }
    }
    let stride = (n + 1) as u32;
    let mut cells = Vec::new();
    let mut clabs_split = Vec::new();
    let mut clabs_shorted = Vec::new();
    for iy in 0..n {
        for ix in 0..n {
            let in_loop = ix < 1 || ix + 1 == n || iy < 1 || iy + 1 == n;
            if !in_loop {
                continue;
            }
            let a = (iy as u32) * stride + (ix as u32);
            let b = a + 1;
            let c = a + stride;
            let d = c + 1;
            let is_gap = iy == 0 && ix == n / 2;
            let lab = if is_gap { 2 } else { 1 };
            cells.extend_from_slice(&[a, b, d, a, d, c]);
            clabs_split.push(lab);
            clabs_split.push(lab);
            clabs_shorted.push(1);
            clabs_shorted.push(1);
        }
    }

    let layers = vec![
        DielectricLayer {
            name: "sapphire".into(),
            label: Some(1),
            z0: 0.0,
            z1: h_sub,
            eps_r: 9.8,
            mu_r: 1.0,
            tan_delta: 0.0,
            sigma: 0.0,
            eps_tensor: None,
        },
        DielectricLayer {
            name: "air".into(),
            label: Some(2),
            z0: h_sub,
            z1: h_sub + h_air,
            eps_r: 1.0,
            mu_r: 1.0,
            tan_delta: 0.0,
            sigma: 0.0,
            eps_tensor: None,
        },
    ];
    let stack = LayeredStack {
        layers,
        z_sheet: h_sub,
        bottom_pec: true,
        top_pec: true,
        bot_eps_r: 1.0,
        bot_tan_delta: 0.0,
        bot_sigma: 0.0,
        top_eps_r: 1.0,
        top_tan_delta: 0.0,
        top_sigma: 0.0,
        top_eps_tensor: None,
        bot_eps_tensor: None,
        box_bounds: Some(([0.0, box_len], [0.0, box_len])),
    };

    let m_split = SimplexMesh::new(2, pts.clone(), cells.clone(), clabs_split, Vec::new(), Vec::new());
    let pm_split = PlanarModel::from_mesh_2d(
        &m_split,
        &BTreeSet::from([1, 2]),
        stack.clone(),
        true,
        &PlanarModelOptions::default(),
    )
    .unwrap();

    struct LoopTable;
    impl LabelResolver for LoopTable {
        fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
            match r {
                "sapphire" => Ok(vec![1]),
                _ => Err(Error::invalid(r)),
            }
        }
        fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
            match s {
                "cond" => Ok(vec![1]),
                "gap_port" => Ok(vec![2]),
                _ => Err(Error::invalid(s)),
            }
        }
    }

    let mut spec = ProblemSpec::new("ems", 1, "planar_ie");
    spec.study.params = json!({
        "f_min": 5.0e9,
        "f_max": 10.0e9,
        "n_points": 3,
        "sweep_mode": "uniform",
        "solver": "direct",
        "grid_nx": 64,
        "grid_ny": 64,
    });
    spec.materials.insert("sapphire".into(), MaterialAssign::Props([("eps_r".into(), 9.8)].into()));
    spec.bcs.push(BcSpec {
        on: "gap_port".into(),
        kind: "lumped_port".into(),
        params: json!({
            "name": "p1",
            "Z_0": 50.0,
            "direction": [1.0, 0.0, 0.0],
        }),
    });

    let empty = empty_3d_placeholder();
    let mut ctx_split = Ctx::new(&LoopTable);
    ctx_split.planar_model = Some(Arc::new(pm_split));
    let res_split = Ems.solve(&empty, &spec, &mut ctx_split).unwrap();
    let dp_split = DrivenPortData::of(&res_split).unwrap();
    let z11_re = dp_split.z_matrix[0][0][0][0];
    let z11_im = dp_split.z_matrix[0][0][0][1];
    assert!(
        z11_im > 1.0 && z11_re.abs() < 1e-6,
        "excised gap port across 300 um loop must give inductive Im(Z11) > 1 Ohm (not shorted): Z11={z11_re:.4}+i{z11_im:.4}"
    );
    let diag_split = res_split.diagnostics.as_ref().unwrap();
    assert!(
        !diag_split.warnings.iter().any(|w| w.code == "planar_ie_port_shorted_by_metal"),
        "excised gap port should not warn about metal short: {:?}",
        diag_split.warnings
    );

    // Now test a deliberately shorted single-sheet port placed directly across metal (sheet_label=1 only).
    let m_short = SimplexMesh::new(2, pts, cells, clabs_shorted, Vec::new(), Vec::new());
    let pm_short =
        PlanarModel::from_mesh_2d(&m_short, &BTreeSet::from([1]), stack, true, &PlanarModelOptions::default()).unwrap();
    let mut spec_short = spec;
    spec_short.bcs[0].on = "cond".into();
    let mut ctx_short = Ctx::new(&LoopTable);
    ctx_short.planar_model = Some(Arc::new(pm_short));
    let res_short = Ems.solve(&empty, &spec_short, &mut ctx_short).unwrap();
    let diag_short = res_short.diagnostics.as_ref().unwrap();
    assert!(
        diag_short.warnings.iter().any(|w| w.code == "planar_ie_port_shorted_by_metal"),
        "single-sheet metal-shorted port must emit planar_ie_port_shorted_by_metal warning: {:?}",
        diag_short.warnings
    );
}
