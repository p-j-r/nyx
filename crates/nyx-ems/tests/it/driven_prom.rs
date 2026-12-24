// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-
//! Quantitative verification of Milestone 5 (`Study::Driven`, `lumped_port`, `waveport`, and
//! Hermite Tangential Galerkin PROM fast frequency sweep) and Acceptance Benchmark Test 6.

use femcore::linalg::csr::{c, C};
use femcore::meshing::geomdrive::MeshedGeom;
use femcore::meshing::{mesh_model, MeshPlan};
use geom::model::Model;
use nyx_ems::ibc::{resolve_jj_l_and_ej, MU0};
use nyx_ems::{Ems, C0};
use nyx_physics::{
    BcSpec, CircuitRom, Ctx, DrivenPortData, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec,
};
use serde_json::json;
use std::f64::consts::PI;

struct GeomResolver<'a>(&'a MeshedGeom);

impl LabelResolver for GeomResolver<'_> {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        let v = self.0.domains(region);
        if v.is_empty() {
            Err(Error::invalid(format!("no region '{region}'")))
        } else {
            Ok(v)
        }
    }
    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        let v = self.0.boundary(selector);
        if !v.is_empty() {
            return Ok(v);
        }
        self.0.select(selector).map_err(Error::invalid)
    }
}

struct BlockResolver;

impl LabelResolver for BlockResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        match region {
            "air" | "guide" => Ok(vec![1]),
            _ => Err(Error::invalid(format!("no region '{region}'"))),
        }
    }
    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        match selector {
            "x0" => Ok(vec![1]),
            "y0" => Ok(vec![2]),
            "z0" => Ok(vec![3]),
            "z1" => Ok(vec![4]),
            "y1" => Ok(vec![5]),
            "x1" => Ok(vec![6]),
            _ => Err(Error::invalid(format!("no boundary '{selector}'"))),
        }
    }
}

/// Builds a 3D coupled feedline + transmon/resonator chip mesh on silicon (`eps_r = 11.45`) + air (`eps_r = 1.0`).
/// - Feedline on the left (`x in [-520 um, -340 um]`):
///   - `port1_sheet`: `y in [-700 um, -460 um]` (connects exterior ground wall at `y = -700 um` to `feed_trace`)
///   - `feed_trace`: `y in [-460 um, +460 um]`
///   - `port2_sheet`: `y in [+460 um, +700 um]` (connects `feed_trace` to exterior ground wall at `y = +700 um`)
/// - Coupled transmon/resonator on the right (`x in [-140 um, +420 um]`):
///   - `res_pad1`: `y in [-500 um, -60 um]`
///   - `res_pad2`: `y in [+60 um, +500 um]`
///   - `jj_sheet`: `x in [+40 um, +240 um], y in [-60 um, +60 um]`
fn build_coupled_feedline_resonator_mesh() -> MeshedGeom {
    let mut m = Model::new_3d();
    let (w_box, l_box, h_sub, h_air) = (1.4e-3, 1.4e-3, 300e-6, 300e-6);
    let si = m.box_("si_box", (-w_box / 2.0, -l_box / 2.0, -h_sub), (w_box / 2.0, l_box / 2.0, 0.0));
    let air = m.box_("air_box", (-w_box / 2.0, -l_box / 2.0, 0.0), (w_box / 2.0, l_box / 2.0, h_air));

    let p1_2d = m.rect("p1_2d", (-520e-6, -700e-6), (-340e-6, -460e-6));
    m.sheet("port1_sheet", p1_2d, 0.0);

    let feed_2d = m.rect("feed_2d", (-520e-6, -460e-6), (-340e-6, 460e-6));
    m.sheet("feed_trace", feed_2d, 0.0);

    let p2_2d = m.rect("p2_2d", (-520e-6, 460e-6), (-340e-6, 700e-6));
    m.sheet("port2_sheet", p2_2d, 0.0);

    let pad1_2d = m.rect("pad1_2d", (-140e-6, -500e-6), (420e-6, -60e-6));
    m.sheet("res_pad1", pad1_2d, 0.0);

    let pad2_2d = m.rect("pad2_2d", (-140e-6, 60e-6), (420e-6, 500e-6));
    m.sheet("res_pad2", pad2_2d, 0.0);

    let jj_2d = m.rect("jj_2d", (40e-6, -60e-6), (240e-6, 60e-6));
    m.sheet("jj_sheet", jj_2d, 0.0);

    m.overlay(&[("si", si), ("air", air)]);
    mesh_model(&m.list, &MeshPlan::simple(240e-6)).expect("3D coupled feedline + resonator sheet mesh")
}

/// Interpolates the positive-slope zero crossing $\operatorname{Im}[Y(\omega_p)] = 0$ nearest `f_target_hz`.
fn find_admittance_zero_crossing(freqs_hz: &[f64], im_y: &[f64], f_target_hz: f64) -> Option<f64> {
    let mut best: Option<f64> = None;
    for k in 0..(freqs_hz.len().saturating_sub(1)) {
        let (y0, y1) = (im_y[k], im_y[k + 1]);
        // Parallel LC resonance has d(Im Y)/d(omega) > 0: crosses from negative to positive
        if y0 <= 0.0 && y1 >= 0.0 && (y1 - y0) > 0.0 {
            let t = (-y0) / (y1 - y0);
            let f_zero = freqs_hz[k] + t * (freqs_hz[k + 1] - freqs_hz[k]);
            if best.is_none_or(|b| (f_zero - f_target_hz).abs() < (b - f_target_hz).abs()) {
                best = Some(f_zero);
            }
        }
    }
    best
}

#[test]
fn test_6_driven_coupled_resonator_feedline_prom_and_bbq_admittance() {
    let g = build_coupled_feedline_resonator_mesh();
    let exchange = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let resolver = GeomResolver(&g);
    eprintln!("Test 6 3D mesh: {} cells, {} points, {} facets", g.mesh.n_cells(), g.mesh.n_points(), g.mesh.n_facets());

    let e_j_hz = 20.0e9;
    let c_j_f = 35.0e-15;
    let (l_j_h, _) = resolve_jj_l_and_ej(0.0, e_j_hz);

    // -------------------------------------------------------------------------
    // Step 1: Solve the 3D `cavity` eigenmode problem with `lumped_jj` on the identical mesh
    // -------------------------------------------------------------------------
    let mut spec_cav = ProblemSpec::new("ems", 1, "cavity");
    spec_cav.study.params = json!({ "n_modes": 2, "f_search": 5.5e9 });
    spec_cav.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
    spec_cav.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    for sheet in ["feed_trace", "res_pad1", "res_pad2"] {
        spec_cav.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
    }
    spec_cav.bcs.push(BcSpec {
        on: "jj_sheet".into(),
        kind: "lumped_jj".into(),
        params: json!({
            "name": "Q1_JJ",
            "E_j_Hz": e_j_hz,
            "C_j": c_j_f,
            "direction": [0.0, 1.0, 0.0],
            "formulation": "rank1"
        }),
    });

    let res_cav = Ems.solve(&exchange, &spec_cav, &mut Ctx::new(&resolver)).unwrap();
    let rom_cav = CircuitRom::of(&res_cav).expect("CircuitRom on cavity solve");
    // Pick the transmon/resonator eigenmode (dominant JJ inductive participation)
    let jj_mode = rom_cav
        .modes
        .iter()
        .max_by(|a, b| a.u_ind_jj_j[0].partial_cmp(&b.u_ind_jj_j[0]).unwrap())
        .expect("transmon mode found");
    let f_cavity_hz = jj_mode.freq_hz;
    eprintln!(
        "Cavity eigenfrequency with lumped_jj: f_cavity = {:.6} GHz (U_ind_jj = {:.4})",
        f_cavity_hz / 1e9,
        jj_mode.u_ind_jj_j[0]
    );
    assert!(jj_mode.u_ind_jj_j[0] > 0.2, "expected significant JJ participation, got {}", jj_mode.u_ind_jj_j[0]);

    // -------------------------------------------------------------------------
    // Step 2: Run 3-port `study = "driven"` (500 points, prom_tol = 1e-3)
    //         Port 1 & Port 2 on feedline, Port 3 ("JJ_port") on jj_sheet for BBQ admittance Y_JJ(omega)
    // -------------------------------------------------------------------------
    let f_min = (0.78 * f_cavity_hz).max(3.0e9);
    let f_max = 1.22 * f_cavity_hz;

    let build_driven_3port_spec = |n_pts: usize, f_lo: f64, f_hi: f64, prom_tol: serde_json::Value| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({
            "f_min": f_lo,
            "f_max": f_hi,
            "n_points": n_pts,
            "prom_tol": prom_tol
        });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        for sheet in ["feed_trace", "res_pad1", "res_pad2"] {
            s.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
        }
        s.bcs.push(BcSpec {
            on: "port1_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "port2_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port2", "Z_0": 50.0, "direction": [0.0, -1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "jj_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "JJ_port", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s
    };

    let spec_prom_500 = build_driven_3port_spec(500, f_min, f_max, json!(1e-3));
    let res_prom_500 = Ems.solve(&exchange, &spec_prom_500, &mut Ctx::new(&resolver)).unwrap();
    let data_500 = DrivenPortData::of(&res_prom_500).expect("DrivenPortData emitted");
    let rom_sweep_s = res_prom_500.scalar("rom_sweep_seconds").unwrap_or(0.0);

    eprintln!(
        "500-point 3-port PROM sweep: hdm_solves = {}, rom_dim = {}, max_residual = {:.3e}, rom_sweep_seconds = {:.4} s, total_seconds = {:.4} s",
        data_500.hdm_solves,
        data_500.rom_dim,
        data_500.max_residual,
        rom_sweep_s,
        res_prom_500.seconds
    );

    assert_eq!(data_500.freqs_hz.len(), 500);
    assert_eq!(data_500.ports, vec!["port1", "port2", "JJ_port"]);
    assert!(data_500.hdm_solves <= 12, "PROM required {} HDM solves (must be <= 12)", data_500.hdm_solves);
    assert!(rom_sweep_s < 1.0, "500-point ROM projection sweep took {:.4} s (must be < 1.0 s)", rom_sweep_s);
    assert!(data_500.max_residual < 1e-3, "PROM max residual {:.3e} >= 1e-3", data_500.max_residual);

    // -------------------------------------------------------------------------
    // Step 3: BBQ Admittance zero-crossing Im[Y_JJ(omega_p)] = 0 vs cavity eigenfrequency (< 0.1%)
    // -------------------------------------------------------------------------
    // 1) Open-circuited feedline ports (I_1 = I_2 = 0 => Y_EM,JJ = 1 / Z_{2,2}, matching the cavity BC!)
    // 2) Short-circuited feedline ports (V_1 = V_2 = 0 => Y_EM,JJ = Y_{2,2})
    let mut im_y_tot_open = Vec::with_capacity(500);
    let mut im_y_tot_short = Vec::with_capacity(500);
    for (k, &f) in data_500.freqs_hz.iter().enumerate() {
        let omega = 2.0 * PI * f;
        let y_jj_shunt_im = omega * c_j_f - 1.0 / (omega * l_j_h);

        let z33 = c(data_500.z_matrix[k][2][2][0], data_500.z_matrix[k][2][2][1]);
        let y_em_open = c(1.0, 0.0) / z33;
        im_y_tot_open.push(y_em_open.im + y_jj_shunt_im);

        let y33_im = data_500.y_matrix[k][2][2][1];
        im_y_tot_short.push(y33_im + y_jj_shunt_im);
    }

    let f_bbq_open = find_admittance_zero_crossing(&data_500.freqs_hz, &im_y_tot_open, f_cavity_hz)
        .expect("zero crossing of Im[Y_tot^open] found");
    let f_bbq_short = find_admittance_zero_crossing(&data_500.freqs_hz, &im_y_tot_short, f_cavity_hz)
        .expect("zero crossing of Im[Y_tot^short] found");

    let rel_err_open_pct = ((f_bbq_open - f_cavity_hz).abs() / f_cavity_hz) * 100.0;
    let rel_err_short_pct = ((f_bbq_short - f_cavity_hz).abs() / f_cavity_hz) * 100.0;
    eprintln!(
        "BBQ zero-crossing frequency: f_BBQ(open) = {:.6} GHz (err = {:.5}%), f_BBQ(short) = {:.6} GHz (err = {:.5}%) vs f_cavity = {:.6} GHz",
        f_bbq_open / 1e9,
        rel_err_open_pct,
        f_bbq_short / 1e9,
        rel_err_short_pct,
        f_cavity_hz / 1e9
    );
    assert!(
        rel_err_open_pct < 0.1,
        "BBQ zero-crossing {:.6} GHz differs from cavity eigenfrequency {:.6} GHz by {:.4}% (>= 0.1%)",
        f_bbq_open / 1e9,
        f_cavity_hz / 1e9,
        rel_err_open_pct
    );
    assert!(
        rel_err_short_pct < 0.1,
        "BBQ short-circuit zero-crossing {:.6} GHz differs from cavity eigenfrequency {:.6} GHz by {:.4}% (>= 0.1%)",
        f_bbq_short / 1e9,
        f_cavity_hz / 1e9,
        rel_err_short_pct
    );

    // -------------------------------------------------------------------------
    // Step 4: Compare PROM (prom_tol = 1e-3) against direct HDM (prom_tol = null) on identical grid
    //         AND verify 2-port feedline S21 with lumped_jj active on jj_sheet!
    // -------------------------------------------------------------------------
    let build_driven_2port_with_jj = |n_pts: usize, prom_tol: serde_json::Value| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({
            "f_min": f_min,
            "f_max": f_max,
            "n_points": n_pts,
            "prom_tol": prom_tol
        });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        for sheet in ["feed_trace", "res_pad1", "res_pad2"] {
            s.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
        }
        s.bcs.push(BcSpec {
            on: "port1_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "port2_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port2", "Z_0": 50.0, "direction": [0.0, -1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "jj_sheet".into(),
            kind: "lumped_jj".into(),
            params: json!({
                "name": "Q1_JJ",
                "E_j_Hz": e_j_hz,
                "C_j": c_j_f,
                "direction": [0.0, 1.0, 0.0],
                "formulation": "rank1"
            }),
        });
        s
    };

    // Run 500-point PROM on 2-port feedline + lumped_jj, and compare at 11 evenly spaced checkpoints against direct HDM (prom_tol = null)
    let res_2p_500 =
        Ems.solve(&exchange, &build_driven_2port_with_jj(500, json!(1e-3)), &mut Ctx::new(&resolver)).unwrap();
    let d_2p_500 = DrivenPortData::of(&res_2p_500).unwrap();
    let rom_2p_s = res_2p_500.scalar("rom_sweep_seconds").unwrap_or(0.0);
    assert!(d_2p_500.hdm_solves <= 12);
    assert!(rom_2p_s < 1.0);

    // Compare 11-point direct HDM (`prom_tol: null`) vs 11-point PROM (`prom_tol: 1e-3`) on both the 3-port and 2-port circuits
    let n_chk = 11usize;
    let res_3p_prom = Ems
        .solve(&exchange, &build_driven_3port_spec(n_chk, f_min, f_max, json!(1e-3)), &mut Ctx::new(&resolver))
        .unwrap();
    let res_3p_hdm = Ems
        .solve(
            &exchange,
            &build_driven_3port_spec(n_chk, f_min, f_max, serde_json::Value::Null),
            &mut Ctx::new(&resolver),
        )
        .unwrap();
    let d_3p_prom = DrivenPortData::of(&res_3p_prom).unwrap();
    let d_3p_hdm = DrivenPortData::of(&res_3p_hdm).unwrap();
    assert_eq!(d_3p_hdm.hdm_solves, n_chk);
    assert_eq!(d_3p_hdm.rom_dim, 0);

    let mut max_rel_s21_err_3p = 0.0_f64;
    let mut max_rel_s_err_3p = 0.0_f64;
    for k in 0..n_chk {
        let s21_p = c(d_3p_prom.s_matrix[k][1][0][0], d_3p_prom.s_matrix[k][1][0][1]);
        let s21_h = c(d_3p_hdm.s_matrix[k][1][0][0], d_3p_hdm.s_matrix[k][1][0][1]);
        let err_s21 = (s21_p - s21_h).norm() / s21_h.norm().max(1e-12);
        max_rel_s21_err_3p = max_rel_s21_err_3p.max(err_s21);

        let mut diff2 = 0.0;
        let mut norm2 = 0.0;
        for r in 0..3 {
            for col in 0..3 {
                let sp = c(d_3p_prom.s_matrix[k][r][col][0], d_3p_prom.s_matrix[k][r][col][1]);
                let sh = c(d_3p_hdm.s_matrix[k][r][col][0], d_3p_hdm.s_matrix[k][r][col][1]);
                diff2 += (sp - sh).norm_sqr();
                norm2 += sh.norm_sqr();
            }
        }
        max_rel_s_err_3p = max_rel_s_err_3p.max((diff2 / norm2.max(1e-24)).sqrt());
    }

    let res_2p_prom =
        Ems.solve(&exchange, &build_driven_2port_with_jj(n_chk, json!(1e-3)), &mut Ctx::new(&resolver)).unwrap();
    let res_2p_hdm = Ems
        .solve(&exchange, &build_driven_2port_with_jj(n_chk, serde_json::Value::Null), &mut Ctx::new(&resolver))
        .unwrap();
    let d_2p_prom = DrivenPortData::of(&res_2p_prom).unwrap();
    let d_2p_hdm = DrivenPortData::of(&res_2p_hdm).unwrap();

    let mut max_rel_s21_err_2p = 0.0_f64;
    for k in 0..n_chk {
        let s21_p = c(d_2p_prom.s_matrix[k][1][0][0], d_2p_prom.s_matrix[k][1][0][1]);
        let s21_h = c(d_2p_hdm.s_matrix[k][1][0][0], d_2p_hdm.s_matrix[k][1][0][1]);
        let err_s21 = (s21_p - s21_h).norm() / s21_h.norm().max(1e-12);
        max_rel_s21_err_2p = max_rel_s21_err_2p.max(err_s21);
    }

    eprintln!(
        "PROM vs Direct HDM max relative S21 error: 3-port = {:.3e} (full S-matrix = {:.3e}), 2-port+JJ = {:.3e}",
        max_rel_s21_err_3p, max_rel_s_err_3p, max_rel_s21_err_2p
    );
    assert!(
        max_rel_s21_err_3p < 1e-3,
        "3-port PROM vs direct HDM max relative S21 error {:.3e} >= 1e-3",
        max_rel_s21_err_3p
    );
    assert!(
        max_rel_s21_err_2p < 1e-3,
        "2-port+JJ PROM vs direct HDM max relative S21 error {:.3e} >= 1e-3",
        max_rel_s21_err_2p
    );

    // Check reciprocity and lossless unitarity (S^H S = I) across the 500-point 2-port+JJ sweep
    let mut max_recip_err = 0.0_f64;
    let mut max_unitarity_err = 0.0_f64;
    for sm in d_2p_500.s_matrix.iter().take(500) {
        let s11 = c(sm[0][0][0], sm[0][0][1]);
        let s21 = c(sm[1][0][0], sm[1][0][1]);
        let s12 = c(sm[0][1][0], sm[0][1][1]);
        let s22 = c(sm[1][1][0], sm[1][1][1]);
        max_recip_err = max_recip_err.max((s21 - s12).norm());
        let p_col1 = s11.norm_sqr() + s21.norm_sqr();
        let p_col2 = s12.norm_sqr() + s22.norm_sqr();
        max_unitarity_err = max_unitarity_err.max((p_col1 - 1.0).abs()).max((p_col2 - 1.0).abs());
    }
    eprintln!(
        "500-point 2-port+JJ max reciprocity error |S21 - S12| = {:.3e}, max unitarity error ||S_col|^2 - 1| = {:.3e}",
        max_recip_err, max_unitarity_err
    );
    assert!(max_recip_err < 1e-12, "reciprocity error {max_recip_err:e} >= 1e-12");
    assert!(max_unitarity_err < 1e-10, "lossless unitarity error {max_unitarity_err:e} >= 1e-10");
}

#[test]
fn test_6_waveport_3d_through_line_s_parameters_and_prom_accuracy() {
    // Rectangular waveguide WR-90 section: x in [0, a], y in [0, L], z in [0, b]
    // Fundamental TE10 mode has E_z(x) = sin(pi x / a), cutoff f_c = c_0 / (2 a) = 6.557 GHz.
    let (a, l, b) = (22.86e-3, 12.0e-3, 10.16e-3);
    let mesh = femcore::testkit::block(a, l, b, 6, 4, 2);
    let exchange = Mesh::from_solver_mesh(&mesh).unwrap();
    let f_c = C0 / (2.0 * a);

    let build_wp_spec = |n_pts: usize, prom_tol: serde_json::Value| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 2, "driven");
        s.study.params = json!({
            "f_min": 8.0e9,
            "f_max": 12.0e9,
            "n_points": n_pts,
            "prom_tol": prom_tol
        });
        s.materials.insert("guide".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        s.bcs.push(BcSpec { on: "y0".into(), kind: "waveport".into(), params: json!({ "name": "wg_in", "mode": 1 }) });
        s.bcs.push(BcSpec { on: "y1".into(), kind: "waveport".into(), params: json!({ "name": "wg_out", "mode": 1 }) });
        s
    };

    // 1. Run 201-point PROM waveport sweep
    let res_prom = Ems.solve(&exchange, &build_wp_spec(201, json!(1e-3)), &mut Ctx::new(&BlockResolver)).unwrap();
    let data = DrivenPortData::of(&res_prom).expect("DrivenPortData on waveport solve");
    let rom_sweep_s = res_prom.scalar("rom_sweep_seconds").unwrap_or(0.0);

    let mut min_s21 = f64::INFINITY;
    let mut max_s11 = 0.0_f64;
    let mut max_z0_rel_err = 0.0_f64;
    let mut max_phase_err_rad = 0.0_f64;

    for (k, &f) in data.freqs_hz.iter().enumerate() {
        let s11 = c(data.s_matrix[k][0][0][0], data.s_matrix[k][0][0][1]);
        let s21 = c(data.s_matrix[k][1][0][0], data.s_matrix[k][1][0][1]);
        let s12 = c(data.s_matrix[k][0][1][0], data.s_matrix[k][0][1][1]);
        let s22 = c(data.s_matrix[k][1][1][0], data.s_matrix[k][1][1][1]);

        min_s21 = min_s21.min(s21.norm()).min(s12.norm());
        max_s11 = max_s11.max(s11.norm()).max(s22.norm());

        // Check analytical TE10 wave impedance Z_TE10 = (omega mu_0) / beta
        let omega = 2.0 * PI * f;
        let k0 = omega / C0;
        let kc = PI / a;
        let beta_analytic = (k0 * k0 - kc * kc).sqrt();
        let z0_analytic = omega * MU0 / beta_analytic;
        let z0_fem = data.z0_ohm[k][0][0];
        let z0_err = (z0_fem - z0_analytic).abs() / z0_analytic;
        max_z0_rel_err = max_z0_rel_err.max(z0_err);

        // Check transmission phase S21 ~ exp(-i beta L)
        let s21_analytic = C::from_polar(1.0, -beta_analytic * l);
        let phase_err = (s21 - s21_analytic).norm();
        max_phase_err_rad = max_phase_err_rad.max(phase_err);
        let _ = f_c;
    }

    eprintln!(
        "Waveport 3D through-line (201 pts, order 2): hdm_solves = {}, rom_dim = {}, min |S21| = {:.6}, max |S11| = {:.6}, max Z0 rel err = {:.3e}, max |S21 - e^(-i beta L)| = {:.3e}, rom_sweep = {:.4} s",
        data.hdm_solves,
        data.rom_dim,
        min_s21,
        max_s11,
        max_z0_rel_err,
        max_phase_err_rad,
        rom_sweep_s
    );

    assert!(data.hdm_solves <= 12, "waveport PROM hdm_solves = {} > 12", data.hdm_solves);
    assert!(min_s21 > 0.99, "waveport min |S21| = {min_s21:.6} <= 0.99");
    assert!(max_s11 < 0.05, "waveport max |S11| = {max_s11:.6} >= 0.05");
    assert!(max_z0_rel_err < 5e-3, "waveport Z0 relative error {max_z0_rel_err:e} >= 5e-3");
    assert!(max_phase_err_rad < 5e-3, "waveport max |S21 - exp(-i beta L)| = {max_phase_err_rad:e} >= 5e-3");

    // 2. Compare PROM vs direct HDM (`prom_tol = null`) across 11 frequencies
    let n_chk = 11usize;
    let res_p11 = Ems.solve(&exchange, &build_wp_spec(n_chk, json!(1e-3)), &mut Ctx::new(&BlockResolver)).unwrap();
    let res_h11 =
        Ems.solve(&exchange, &build_wp_spec(n_chk, serde_json::Value::Null), &mut Ctx::new(&BlockResolver)).unwrap();
    let d_p11 = DrivenPortData::of(&res_p11).unwrap();
    let d_h11 = DrivenPortData::of(&res_h11).unwrap();

    let mut max_wp_prom_err = 0.0_f64;
    for k in 0..n_chk {
        let s21_p = c(d_p11.s_matrix[k][1][0][0], d_p11.s_matrix[k][1][0][1]);
        let s21_h = c(d_h11.s_matrix[k][1][0][0], d_h11.s_matrix[k][1][0][1]);
        let err = (s21_p - s21_h).norm() / s21_h.norm().max(1e-12);
        max_wp_prom_err = max_wp_prom_err.max(err);
    }
    eprintln!("Waveport PROM vs direct HDM max relative S21 error = {:.3e}", max_wp_prom_err);
    assert!(max_wp_prom_err < 1e-3, "waveport PROM vs direct HDM error {max_wp_prom_err:e} >= 1e-3");
}

#[test]
fn driven_study_and_port_condition_validation_checks() {
    let mesh = femcore::testkit::block(0.02, 0.01, 0.01, 3, 2, 2);
    let exchange = Mesh::from_solver_mesh(&mesh).unwrap();

    // 1. lumped_port outside Study::Cavity | Study::Driven (e.g. 2D modes) is rejected, and succeeds in cavity
    let mesh2 = femcore::testkit::rect_split_x(0.02, 0.01, 0.01, 0.005);
    let exchange2 = Mesh::from_solver_mesh(&mesh2).unwrap();
    let mut bad_modes = ProblemSpec::new("ems", 1, "modes");
    bad_modes.study.params = json!({ "freq": 10e9, "n_target": 1.0, "n_modes": 1 });
    bad_modes.bcs.push(BcSpec {
        on: "y0".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "p1", "Z_0": 50.0 }),
    });
    let err = Ems.solve(&exchange2, &bad_modes, &mut Ctx::new(&BlockResolver)).unwrap_err();
    assert!(err.to_string().contains("belongs to the cavity, driven, or planar_ie study"), "{err}");

    let mut ok_cav = ProblemSpec::new("ems", 1, "cavity");
    ok_cav.study.params = json!({ "f_search": 10e9, "n_modes": 1 });
    ok_cav.bcs.push(BcSpec {
        on: "y0".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "p1", "Z_0": 50.0 }),
    });
    let cav_res = Ems.solve(&exchange, &ok_cav, &mut Ctx::new(&BlockResolver)).unwrap();
    let cav_rom = CircuitRom::of(&cav_res).expect("CircuitRom emitted for cavity with lumped_port");
    assert_eq!(cav_rom.ports.len(), 1);
    assert_eq!(cav_rom.ports[0].kind, "lumped_port");
    assert_eq!(cav_rom.ports[0].z0_ohm, Some(50.0));

    // 2. waveport outside Study::Driven / Study::Eme is rejected
    let mut bad_wp = ProblemSpec::new("ems", 1, "cavity");
    bad_wp.study.params = json!({ "f_search": 10e9, "n_modes": 1 });
    bad_wp.bcs.push(BcSpec { on: "y0".into(), kind: "waveport".into(), params: json!({ "name": "p1", "mode": 1 }) });
    let err = Ems.solve(&exchange, &bad_wp, &mut Ctx::new(&BlockResolver)).unwrap_err();
    assert!(err.to_string().contains("belongs to the driven or eme study"), "{err}");

    // 3. Duplicate port names are rejected
    let mut dup = ProblemSpec::new("ems", 1, "driven");
    dup.study.params = json!({ "f_min": 8e9, "f_max": 10e9, "n_points": 5 });
    dup.bcs.push(BcSpec { on: "y0".into(), kind: "waveport".into(), params: json!({ "name": "same_name" }) });
    dup.bcs.push(BcSpec { on: "y1".into(), kind: "waveport".into(), params: json!({ "name": "same_name" }) });
    let err = Ems.solve(&exchange, &dup, &mut Ctx::new(&BlockResolver)).unwrap_err();
    assert!(err.to_string().contains("duplicate port name"), "{err}");

    // 4. f_max < f_min is rejected
    let mut bad_freq = ProblemSpec::new("ems", 1, "driven");
    bad_freq.study.params = json!({ "f_min": 10e9, "f_max": 8e9, "n_points": 5 });
    bad_freq.bcs.push(BcSpec { on: "y0".into(), kind: "waveport".into(), params: json!({ "name": "p1" }) });
    let err = Ems.solve(&exchange, &bad_freq, &mut Ctx::new(&BlockResolver)).unwrap_err();
    assert!(err.to_string().contains("f_min <= f_max"), "{err}");

    // 5. Sizing for "driven" uses f_max and headroom 1.0 (and derives f_max from freqs_hz when given)
    let mut s = ProblemSpec::new("ems", 2, "driven");
    s.study.params = json!({ "f_min": 4e9, "f_max": 10e9, "n_points": 21 });
    s.materials.insert("guide".into(), MaterialAssign::Props([("eps_r".to_string(), 4.0)].into()));
    let sz = Ems.sizing(&s, None);
    assert_eq!(sz.order, 2);
    assert_eq!(sz.headroom, 1.0);
    let expected_lam = C0 / (10e9 * 2.0);
    assert!((sz.wavelengths["guide"] - expected_lam).abs() / expected_lam < 1e-12);

    let mut s_list = ProblemSpec::new("ems", 2, "driven");
    s_list.study.params = json!({ "freqs_hz": [4e9, 6e9, 12e9] });
    s_list.materials.insert("guide".into(), MaterialAssign::Props([("eps_r".to_string(), 4.0)].into()));
    let sz_list = Ems.sizing(&s_list, None);
    let expected_lam_list = C0 / (12e9 * 2.0);
    assert!((sz_list.wavelengths["guide"] - expected_lam_list).abs() / expected_lam_list < 1e-12);

    // 6. Non-ascending freqs_hz is rejected with Error::Invalid
    let mut bad_list = ProblemSpec::new("ems", 1, "driven");
    bad_list.study.params = json!({ "freqs_hz": [6e9, 5e9, 7e9] });
    bad_list.bcs.push(BcSpec { on: "y0".into(), kind: "waveport".into(), params: json!({ "name": "p1" }) });
    let err = Ems.solve(&exchange, &bad_list, &mut Ctx::new(&BlockResolver)).unwrap_err();
    assert!(matches!(err, Error::Invalid(_)), "expected Error::Invalid, got {err:?}");
}

#[test]
fn fr02_and_fr20_prom_budget_strict_tol_zoom_symbolic_lu_and_freqs_hz() {
    let g = build_coupled_feedline_resonator_mesh();
    let exchange = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let resolver = GeomResolver(&g);

    let e_j_hz = 20.0e9;
    let c_j_f = 35.0e-15;

    // Reference cavity frequency
    let mut spec_cav = ProblemSpec::new("ems", 1, "cavity");
    spec_cav.study.params = json!({ "n_modes": 2, "f_search": 5.5e9 });
    spec_cav.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
    spec_cav.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    for sheet in ["feed_trace", "res_pad1", "res_pad2"] {
        spec_cav.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
    }
    spec_cav.bcs.push(BcSpec {
        on: "jj_sheet".into(),
        kind: "lumped_jj".into(),
        params: json!({
            "name": "Q1_JJ",
            "E_j_Hz": e_j_hz,
            "C_j": c_j_f,
            "direction": [0.0, 1.0, 0.0],
            "formulation": "rank1"
        }),
    });
    let res_cav = Ems.solve(&exchange, &spec_cav, &mut Ctx::new(&resolver)).unwrap();
    let rom_cav = CircuitRom::of(&res_cav).unwrap();
    let f_cav =
        rom_cav.modes.iter().max_by(|a, b| a.u_ind_jj_j[0].partial_cmp(&b.u_ind_jj_j[0]).unwrap()).unwrap().freq_hz;

    let make_3port = |study_params: serde_json::Value| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = study_params;
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        for sheet in ["feed_trace", "res_pad1", "res_pad2"] {
            s.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
        }
        s.bcs.push(BcSpec {
            on: "port1_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "port2_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port2", "Z_0": 50.0, "direction": [0.0, -1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "jj_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "JJ_port", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s
    };

    // 1. 3-port PROM with max_hdm_solves = 24, strict_prom_tol = true, seed_freqs_hz = [f_cav]
    let res_seeded = Ems
        .solve(
            &exchange,
            &make_3port(json!({
                "f_min": 0.78 * f_cav,
                "f_max": 1.22 * f_cav,
                "n_points": 101,
                "prom_tol": 1e-4,
                "max_hdm_solves": 24,
                "strict_prom_tol": true,
                "seed_freqs_hz": [f_cav]
            })),
            &mut Ctx::new(&resolver),
        )
        .unwrap();
    let d_seeded = DrivenPortData::of(&res_seeded).unwrap();
    assert!(d_seeded.max_residual <= 1e-4, "residual {}", d_seeded.max_residual);
    assert!(d_seeded.hdm_solves <= 24);
    assert_eq!(res_seeded.scalar("symbolic_count"), Some(1.0), "symbolic LU must be reused across all anchors");
    assert!(
        d_seeded.anchor_freqs_hz.iter().any(|&f| (f - f_cav).abs() < 1e-3 * f_cav),
        "seed frequency should appear in anchors: {:?}",
        d_seeded.anchor_freqs_hz
    );

    // 2. strict_prom_tol = true fails cleanly when budget is exhausted before reaching tol
    let err_strict = Ems
        .solve(
            &exchange,
            &make_3port(json!({
                "f_min": 0.78 * f_cav,
                "f_max": 1.22 * f_cav,
                "n_points": 51,
                "prom_tol": 1e-12,
                "max_hdm_solves": 1,
                "strict_prom_tol": true
            })),
            &mut Ctx::new(&resolver),
        )
        .unwrap_err();
    let msg = err_strict.to_string();
    assert!(msg.contains("max_prom_residual") && msg.contains("prom_tol"), "unexpected error: {msg}");

    // 3. 2 MHz narrowband zoom sweep (verifies unit-L2 y1/y2 normalization + symbolic LU reuse on both PROM & HDM)
    let f_zoom_lo = f_cav - 1.0e6;
    let f_zoom_hi = f_cav + 1.0e6;
    let res_zoom_prom = Ems
        .solve(
            &exchange,
            &make_3port(json!({
                "f_min": f_zoom_lo,
                "f_max": f_zoom_hi,
                "n_points": 5,
                "prom_tol": 1e-5,
                "strict_prom_tol": true
            })),
            &mut Ctx::new(&resolver),
        )
        .unwrap();
    let res_zoom_hdm = Ems
        .solve(
            &exchange,
            &make_3port(json!({
                "f_min": f_zoom_lo,
                "f_max": f_zoom_hi,
                "n_points": 5,
                "prom_tol": null
            })),
            &mut Ctx::new(&resolver),
        )
        .unwrap();
    assert_eq!(res_zoom_prom.scalar("symbolic_count"), Some(1.0));
    assert_eq!(res_zoom_hdm.scalar("symbolic_count"), Some(1.0), "direct HDM loop must reuse symbolic LU");
    let dz_p = DrivenPortData::of(&res_zoom_prom).unwrap();
    let dz_h = DrivenPortData::of(&res_zoom_hdm).unwrap();
    for k in 0..5 {
        let s21_p = c(dz_p.s_matrix[k][1][0][0], dz_p.s_matrix[k][1][0][1]);
        let s21_h = c(dz_h.s_matrix[k][1][0][0], dz_h.s_matrix[k][1][0][1]);
        let err = (s21_p - s21_h).norm() / s21_h.norm().max(1e-12);
        assert!(err < 1e-4, "2 MHz zoom PROM vs HDM error at k={k}: {err:e}");
    }

    // 4. Explicit non-uniform freqs_hz without f_min/f_max
    let custom_freqs =
        vec![0.80 * f_cav, 0.95 * f_cav, 0.995 * f_cav, f_cav, 1.005 * f_cav, 1.05 * f_cav, 1.20 * f_cav];
    let res_custom_prom = Ems
        .solve(
            &exchange,
            &make_3port(json!({
                "freqs_hz": custom_freqs,
                "prom_tol": 1e-4,
                "strict_prom_tol": true
            })),
            &mut Ctx::new(&resolver),
        )
        .unwrap();
    let res_custom_hdm = Ems
        .solve(
            &exchange,
            &make_3port(json!({
                "freqs_hz": custom_freqs,
                "prom_tol": null
            })),
            &mut Ctx::new(&resolver),
        )
        .unwrap();
    let dc_p = DrivenPortData::of(&res_custom_prom).unwrap();
    let dc_h = DrivenPortData::of(&res_custom_hdm).unwrap();
    assert_eq!(dc_p.freqs_hz, custom_freqs);
    assert_eq!(res_custom_prom.scalar("symbolic_count"), Some(1.0));
    assert_eq!(res_custom_hdm.scalar("symbolic_count"), Some(1.0));
    for k in 0..custom_freqs.len() {
        let s21_p = c(dc_p.s_matrix[k][1][0][0], dc_p.s_matrix[k][1][0][1]);
        let s21_h = c(dc_h.s_matrix[k][1][0][0], dc_h.s_matrix[k][1][0][1]);
        let err = (s21_p - s21_h).norm() / s21_h.norm().max(1e-12);
        assert!(err < 1e-3, "non-uniform freqs_hz PROM vs HDM error at k={k}: {err:e}");
    }
}

#[test]
fn fr13_driven_dielectric_loss_tangent_matches_qi_10000() {
    // 3D PEC box cavity (20 mm x 20 mm x 10 mm) with uniform inline loss_tangent = 1e-4 -> exact Q_i = 10000
    let (a, l, b) = (20e-3, 20e-3, 10e-3);
    let mesh = femcore::testkit::block(a, l, b, 4, 4, 2);
    let exchange = Mesh::from_solver_mesh(&mesh).unwrap();
    let f_analytic = (C0 / 2.0) * (1.0 / (a * a) + 1.0 / (l * l)).sqrt();

    // Cavity eigenmode with PMC on y0 (matching high-Z_0 lumped_port open boundary) and loss_tangent = 1e-4 -> exact Q_i = 10000
    let f_pmc_analytic = (C0 / 2.0) * (1.0 / (a * a) + 1.0 / (4.0 * l * l)).sqrt();
    let mut spec_cav = ProblemSpec::new("ems", 2, "cavity");
    spec_cav.study.params = json!({ "n_modes": 1, "f_search": f_pmc_analytic });
    spec_cav.materials.insert(
        "air".into(),
        MaterialAssign::Props([("eps_r".to_string(), 1.0), ("loss_tangent".to_string(), 1.0e-4)].into()),
    );
    spec_cav.bcs.push(BcSpec { on: "y0".into(), kind: "pmc".into(), params: json!({}) });
    let res_cav = Ems.solve(&exchange, &spec_cav, &mut Ctx::new(&BlockResolver)).unwrap();
    let f_cav = res_cav.solutions[0].value.unwrap();
    let q_cav = res_cav.scalar("Q1").unwrap();
    assert!((q_cav - 10_000.0).abs() / 10_000.0 < 1e-3, "cavity Q_i = {q_cav:.2} != 10000");
    let _ = f_analytic;

    // Weakly-coupled driven sweep (Z_0 = 1e9 Ohm on y0 so Q_ext >> Q_i) around f_cav
    let df_span = 0.001 * f_cav; // +/- 0.1% spans ~20 linewidths for Q = 10000
    let mut spec_drv = ProblemSpec::new("ems", 2, "driven");
    spec_drv.study.params = json!({
        "f_min": f_cav - df_span,
        "f_max": f_cav + df_span,
        "n_points": 401,
        "prom_tol": 1e-5,
        "strict_prom_tol": true
    });
    spec_drv.materials.insert(
        "air".into(),
        MaterialAssign::Props([("eps_r".to_string(), 1.0), ("loss_tangent".to_string(), 1.0e-4)].into()),
    );
    spec_drv.bcs.push(BcSpec {
        on: "y0".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "probe", "Z_0": 1.0e9, "direction": [0.0, 0.0, 1.0] }),
    });
    let res_drv = Ems.solve(&exchange, &spec_drv, &mut Ctx::new(&BlockResolver)).unwrap();
    let data = DrivenPortData::of(&res_drv).unwrap();

    // Find peak of Re[Z11(f)] and extract Q_i = f_peak / FWHM (half-maximum of Lorentzian Re[Z11])
    let re_z: Vec<f64> = data.z_matrix.iter().map(|z| z[0][0][0]).collect();
    let (k_pk, &z_max) = re_z.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).expect("non-empty sweep");
    assert!(z_max > 0.0, "Re[Z11] must be positive for passive lossy cavity");
    let half = 0.5 * z_max;
    let mut f_lo_hm = None;
    for k in (0..k_pk).rev() {
        if re_z[k] <= half && re_z[k + 1] >= half {
            let t = (half - re_z[k]) / (re_z[k + 1] - re_z[k]);
            f_lo_hm = Some(data.freqs_hz[k] + t * (data.freqs_hz[k + 1] - data.freqs_hz[k]));
            break;
        }
    }
    let mut f_hi_hm = None;
    for k in k_pk..(re_z.len() - 1) {
        if re_z[k] >= half && re_z[k + 1] <= half {
            let t = (re_z[k] - half) / (re_z[k] - re_z[k + 1]);
            f_hi_hm = Some(data.freqs_hz[k] + t * (data.freqs_hz[k + 1] - data.freqs_hz[k]));
            break;
        }
    }
    let f_lo_hm = f_lo_hm.expect("lower half-max found");
    let f_hi_hm = f_hi_hm.expect("upper half-max found");
    let q_driven = data.freqs_hz[k_pk] / (f_hi_hm - f_lo_hm);
    eprintln!(
        "FR-13 driven loss_tangent=1e-4: f_cav = {:.6} GHz, Q_cav = {:.1}, Q_driven = {:.1}",
        f_cav / 1e9,
        q_cav,
        q_driven
    );
    assert!((q_driven - 10_000.0).abs() / 10_000.0 < 0.02, "driven Q_i = {q_driven:.1} differs from 10000 by > 2%");
    // Passive: |S11| < 1 at resonance
    let s11_pk = c(data.s_matrix[k_pk][0][0][0], data.s_matrix[k_pk][0][0][1]).norm();
    assert!(s11_pk < 1.0 - 1e-6, "lossy cavity |S11| at resonance must be < 1, got {s11_pk}");
}

#[test]
fn fr14_cpw_waveport_n_eff_guess_and_z0_ohm() {
    // 3D CPW through-line on Si (eps_r = 11.45) + air (eps_r = 1.0): quasi-TEM n_eff ~ 2.5
    let mut m = Model::new_3d();
    let (w_box, l_line, h_sub, h_air) = (600e-6, 1.2e-3, 250e-6, 250e-6);
    let (w_trace, s_gap) = (80e-6, 50e-6);
    let si = m.box_("si_box", (-w_box / 2.0, 0.0, -h_sub), (w_box / 2.0, l_line, 0.0));
    let air = m.box_("air_box", (-w_box / 2.0, 0.0, 0.0), (w_box / 2.0, l_line, h_air));
    let tr = m.rect("tr", (-w_trace / 2.0, 0.0), (w_trace / 2.0, l_line));
    m.sheet("cpw_trace", tr, 0.0);
    let gl = m.rect("gl", (-w_box / 2.0, 0.0), (-w_trace / 2.0 - s_gap, l_line));
    m.sheet("cpw_gnd_l", gl, 0.0);
    let gr = m.rect("gr", (w_trace / 2.0 + s_gap, 0.0), (w_box / 2.0, l_line));
    m.sheet("cpw_gnd_r", gr, 0.0);
    m.overlay(&[("si", si), ("air", air)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(180e-6)).expect("CPW waveport mesh");
    let exchange = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let resolver = GeomResolver(&g);

    let mut spec = ProblemSpec::new("ems", 1, "driven");
    spec.study.params = json!({ "f_min": 5.0e9, "f_max": 7.0e9, "n_points": 21, "prom_tol": 1e-3 });
    spec.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
    spec.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    for sheet in ["cpw_trace", "cpw_gnd_l", "cpw_gnd_r"] {
        spec.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
    }
    spec.bcs.push(BcSpec {
        on: "plane(y = 0)".into(),
        kind: "waveport".into(),
        params: json!({ "name": "wp_in", "mode": 1, "n_eff_guess": 2.5, "z0_ohm": 50.0 }),
    });
    spec.bcs.push(BcSpec {
        on: format!("plane(y = {l_line:e})"),
        kind: "waveport".into(),
        params: json!({ "name": "wp_out", "mode": 1, "n_eff_guess": 2.5, "z0_ohm": 50.0 }),
    });

    let res = Ems.solve(&exchange, &spec, &mut Ctx::new(&resolver)).unwrap();
    let data = DrivenPortData::of(&res).unwrap();
    for k in 0..data.freqs_hz.len() {
        assert!((data.z0_ohm[k][0][0] - 50.0).abs() < 1e-12);
        assert!((data.z0_ohm[k][1][0] - 50.0).abs() < 1e-12);
        let s11 = c(data.s_matrix[k][0][0][0], data.s_matrix[k][0][0][1]);
        let s21 = c(data.s_matrix[k][1][0][0], data.s_matrix[k][1][0][1]);
        let s12 = c(data.s_matrix[k][0][1][0], data.s_matrix[k][0][1][1]);
        let s22 = c(data.s_matrix[k][1][1][0], data.s_matrix[k][1][1][1]);
        assert!(s21.norm() > 0.98, "CPW waveport |S21| = {} at k={k}", s21.norm());
        let p_tot = s11.norm_sqr() + s21.norm_sqr();
        assert!(p_tot <= 1.0 + 1e-8 && p_tot > 0.98, "waveport passivity/match |S11|^2+|S21|^2 = {p_tot} at k={k}");
        assert!((s21 - s12).norm() < 1e-10, "reciprocity");
        // Verify Z matrix uses z0_ohm = 50.0: Z (I - S) = 50 (I + S)
        let z11 = c(data.z_matrix[k][0][0][0], data.z_matrix[k][0][0][1]);
        let z12 = c(data.z_matrix[k][0][1][0], data.z_matrix[k][0][1][1]);
        let lhs = z11 * (c(1.0, 0.0) - s11) - z12 * s21;
        let rhs = c(50.0, 0.0) * (c(1.0, 0.0) + s11);
        let rel = (lhs - rhs).norm() / rhs.norm().max(1.0);
        assert!(rel < 1e-10, "Z matrix must reference z0_ohm = 50 Ohm: rel err {rel:e}");
        let _ = s22;
    }
}

#[test]
fn fr24_cpw_even_lumped_port_matches_endcap_and_validates_contact() {
    // 1. Compare balanced `cpw_even` (two lateral slot sheets) vs single end-cap lumped port on a 3D CPW through-line
    let (w_box, l_tot, h_sub, h_air) = (640e-6, 1.4e-3, 250e-6, 250e-6);
    let (w_trace, s_gap, l_port) = (100e-6, 60e-6, 120e-6);

    // Model A: single-gap end-cap ports at y in [0, l_port] and [l_tot - l_port, l_tot]
    let mut m_end = Model::new_3d();
    let si_a = m_end.box_("si_box", (-w_box / 2.0, 0.0, -h_sub), (w_box / 2.0, l_tot, 0.0));
    let air_a = m_end.box_("air_box", (-w_box / 2.0, 0.0, 0.0), (w_box / 2.0, l_tot, h_air));
    let tr_a = m_end.rect("tr", (-w_trace / 2.0, l_port), (w_trace / 2.0, l_tot - l_port));
    m_end.sheet("cpw_trace", tr_a, 0.0);
    let p1_a = m_end.rect("p1", (-w_trace / 2.0, 0.0), (w_trace / 2.0, l_port));
    m_end.sheet("port1", p1_a, 0.0);
    let p2_a = m_end.rect("p2", (-w_trace / 2.0, l_tot - l_port), (w_trace / 2.0, l_tot));
    m_end.sheet("port2", p2_a, 0.0);
    let gl_a = m_end.rect("gl", (-w_box / 2.0, 0.0), (-w_trace / 2.0 - s_gap, l_tot));
    m_end.sheet("cpw_gnd_l", gl_a, 0.0);
    let gr_a = m_end.rect("gr", (w_trace / 2.0 + s_gap, 0.0), (w_box / 2.0, l_tot));
    m_end.sheet("cpw_gnd_r", gr_a, 0.0);
    m_end.overlay(&[("si", si_a), ("air", air_a)]);
    let g_end = mesh_model(&m_end.list, &MeshPlan::simple(160e-6)).expect("CPW end-cap mesh");

    // Model B: balanced cpw_even ports across left and right lateral slots near y=0 and y=l_tot
    let mut m_even = Model::new_3d();
    let si_b = m_even.box_("si_box", (-w_box / 2.0, 0.0, -h_sub), (w_box / 2.0, l_tot, 0.0));
    let air_b = m_even.box_("air_box", (-w_box / 2.0, 0.0, 0.0), (w_box / 2.0, l_tot, h_air));
    let tr_b = m_even.rect("tr", (-w_trace / 2.0, l_port), (w_trace / 2.0, l_tot - l_port));
    m_even.sheet("cpw_trace", tr_b, 0.0);
    let gl_b = m_even.rect("gl", (-w_box / 2.0, 0.0), (-w_trace / 2.0 - s_gap, l_tot));
    m_even.sheet("cpw_gnd_l", gl_b, 0.0);
    let gr_b = m_even.rect("gr", (w_trace / 2.0 + s_gap, 0.0), (w_box / 2.0, l_tot));
    m_even.sheet("cpw_gnd_r", gr_b, 0.0);
    // Two disjoint lateral slots for port 1 (y in [l_port, 2*l_port]) and port 2 (y in [l_tot - 2*l_port, l_tot - l_port])
    let p1_l = m_even.rect("p1_l", (-w_trace / 2.0 - s_gap, l_port), (-w_trace / 2.0, 2.0 * l_port));
    let p1_r = m_even.rect("p1_r", (w_trace / 2.0, l_port), (w_trace / 2.0 + s_gap, 2.0 * l_port));
    let p1_both = m_even.union("p1_both", &[p1_l, p1_r]);
    m_even.sheet("port1_even", p1_both, 0.0);
    let p2_l = m_even.rect("p2_l", (-w_trace / 2.0 - s_gap, l_tot - 2.0 * l_port), (-w_trace / 2.0, l_tot - l_port));
    let p2_r = m_even.rect("p2_r", (w_trace / 2.0, l_tot - 2.0 * l_port), (w_trace / 2.0 + s_gap, l_tot - l_port));
    let p2_both = m_even.union("p2_both", &[p2_l, p2_r]);
    m_even.sheet("port2_even", p2_both, 0.0);
    m_even.overlay(&[("si", si_b), ("air", air_b)]);
    let g_even = mesh_model(&m_even.list, &MeshPlan::simple(160e-6)).expect("CPW cpw_even mesh");

    let run_cpw = |g: &MeshedGeom, even: bool| -> DrivenPortData {
        let ex = Mesh::from_solver_mesh(&g.mesh).unwrap();
        let resv = GeomResolver(g);
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({ "f_min": 4.0e9, "f_max": 8.0e9, "n_points": 21, "prom_tol": 1e-3 });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        for sheet in ["cpw_trace", "cpw_gnd_l", "cpw_gnd_r"] {
            s.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
        }
        if even {
            s.bcs.push(BcSpec {
                on: "port1_even".into(),
                kind: "lumped_port".into(),
                params: json!({ "name": "p1", "Z_0": 50.0, "direction": [1.0, 0.0, 0.0], "mode": "cpw_even" }),
            });
            s.bcs.push(BcSpec {
                on: "port2_even".into(),
                kind: "lumped_port".into(),
                params: json!({ "name": "p2", "Z_0": 50.0, "direction": [1.0, 0.0, 0.0], "mode": "cpw_even" }),
            });
        } else {
            s.bcs.push(BcSpec {
                on: "port1".into(),
                kind: "lumped_port".into(),
                params: json!({ "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0], "mode": "single" }),
            });
            s.bcs.push(BcSpec {
                on: "port2".into(),
                kind: "lumped_port".into(),
                params: json!({ "name": "p2", "Z_0": 50.0, "direction": [0.0, -1.0, 0.0], "mode": "single" }),
            });
        }
        let r = Ems.solve(&ex, &s, &mut Ctx::new(&resv)).unwrap();
        DrivenPortData::of(&r).unwrap()
    };

    let d_end = run_cpw(&g_end, false);
    let d_even = run_cpw(&g_even, true);
    let mut max_db_diff = 0.0_f64;
    for k in 0..d_end.freqs_hz.len() {
        let s21_a = c(d_end.s_matrix[k][1][0][0], d_end.s_matrix[k][1][0][1]);
        let s21_b = c(d_even.s_matrix[k][1][0][0], d_even.s_matrix[k][1][0][1]);
        let s12_b = c(d_even.s_matrix[k][0][1][0], d_even.s_matrix[k][0][1][1]);
        let s11_b = c(d_even.s_matrix[k][0][0][0], d_even.s_matrix[k][0][0][1]);
        let db_a = 20.0 * s21_a.norm().max(1e-30).log10();
        let db_b = 20.0 * s21_b.norm().max(1e-30).log10();
        max_db_diff = max_db_diff.max((db_a - db_b).abs());
        assert!((s21_b - s12_b).norm() < 1e-12, "cpw_even reciprocity");
        assert!((s11_b.norm_sqr() + s21_b.norm_sqr() - 1.0).abs() < 1e-10, "cpw_even lossless unitarity");
    }
    eprintln!("FR-24 cpw_even vs end-cap max |S21| dB diff = {:.4} dB (< 0.2 dB)", max_db_diff);
    assert!(max_db_diff < 0.2, "cpw_even vs end-cap differed by {max_db_diff:.4} dB (>= 0.2 dB)");

    // 2. Disconnected lumped_port with a 10 nm gap from conductor pad -> Error::Invalid (NOT Error::Solver!)
    let mut m_gap = Model::new_3d();
    let si_g = m_gap.box_("si_box", (-500e-6, -500e-6, -200e-6), (500e-6, 500e-6, 0.0));
    let air_g = m_gap.box_("air_box", (-500e-6, -500e-6, 0.0), (500e-6, 500e-6, 200e-6));
    let p_a = m_gap.rect("pad1_r", (-150e-6, -300e-6), (150e-6, -50e-6));
    m_gap.sheet("pad1", p_a, 0.0);
    let p_b = m_gap.rect("pad2_r", (-150e-6, 50e-6 + 10e-9), (150e-6, 300e-6));
    m_gap.sheet("pad2", p_b, 0.0);
    // Sheet touches pad1 at y = -50 um, stops 10 nm short of pad2 at y = +50 um
    let br = m_gap.rect("bridge_r", (-40e-6, -50e-6), (40e-6, 50e-6));
    m_gap.sheet("bridge", br, 0.0);
    m_gap.overlay(&[("si", si_g), ("air", air_g)]);
    let g_gap = mesh_model(&m_gap.list, &MeshPlan::simple(180e-6)).expect("disconnected gap mesh");
    let ex_gap = Mesh::from_solver_mesh(&g_gap.mesh).unwrap();
    let resv_gap = GeomResolver(&g_gap);

    let mut s_gap_drv = ProblemSpec::new("ems", 1, "driven");
    s_gap_drv.study.params = json!({ "f_min": 4e9, "f_max": 6e9, "n_points": 5 });
    s_gap_drv.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
    s_gap_drv.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    s_gap_drv.bcs.push(BcSpec { on: "pad1".into(), kind: "pec".into(), params: json!({}) });
    s_gap_drv.bcs.push(BcSpec { on: "pad2".into(), kind: "pec".into(), params: json!({}) });
    s_gap_drv.bcs.push(BcSpec {
        on: "bridge".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "bad_p", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
    });
    let err_drv = Ems.solve(&ex_gap, &s_gap_drv, &mut Ctx::new(&resv_gap)).unwrap_err();
    assert!(
        matches!(err_drv, Error::Invalid(_)),
        "disconnected lumped_port must return Error::Invalid, got {err_drv:?}"
    );

    let mut s_gap_cav = ProblemSpec::new("ems", 1, "cavity");
    s_gap_cav.study.params = json!({ "n_modes": 1, "f_search": 5e9 });
    s_gap_cav.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
    s_gap_cav.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    s_gap_cav.bcs.push(BcSpec { on: "pad1".into(), kind: "pec".into(), params: json!({}) });
    s_gap_cav.bcs.push(BcSpec { on: "pad2".into(), kind: "pec".into(), params: json!({}) });
    s_gap_cav.bcs.push(BcSpec {
        on: "bridge".into(),
        kind: "lumped_jj".into(),
        params: json!({ "name": "bad_jj", "E_j_Hz": 20e9, "direction": [0.0, 1.0, 0.0] }),
    });
    let err_cav = Ems.solve(&ex_gap, &s_gap_cav, &mut Ctx::new(&resv_gap)).unwrap_err();
    assert!(matches!(err_cav, Error::Invalid(_)), "disconnected lumped_jj must return Error::Invalid, got {err_cav:?}");

    // 3. Port stamped inside a single continuous PEC sheet (shorted) -> Error::Invalid
    let mut m_short = Model::new_3d();
    let si_s = m_short.box_("si_box", (-500e-6, -500e-6, -200e-6), (500e-6, 500e-6, 0.0));
    let air_s = m_short.box_("air_box", (-500e-6, -500e-6, 0.0), (500e-6, 500e-6, 200e-6));
    let outer = m_short.rect("outer", (-300e-6, -300e-6), (300e-6, 300e-6));
    let inner = m_short.rect("inner", (-60e-6, -60e-6), (60e-6, 60e-6));
    let frame = m_short.difference("frame", outer, &[inner]);
    m_short.sheet("pec_frame", frame, 0.0);
    m_short.sheet("shorted_port", inner, 0.0);
    m_short.overlay(&[("si", si_s), ("air", air_s)]);
    let g_short = mesh_model(&m_short.list, &MeshPlan::simple(180e-6)).expect("shorted port mesh");
    let ex_short = Mesh::from_solver_mesh(&g_short.mesh).unwrap();
    let resv_short = GeomResolver(&g_short);

    let mut s_short = ProblemSpec::new("ems", 1, "driven");
    s_short.study.params = json!({ "f_min": 4e9, "f_max": 6e9, "n_points": 5 });
    s_short.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
    s_short.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    s_short.bcs.push(BcSpec { on: "pec_frame".into(), kind: "pec".into(), params: json!({}) });
    s_short.bcs.push(BcSpec {
        on: "shorted_port".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "short_p", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
    });
    let err_short = Ems.solve(&ex_short, &s_short, &mut Ctx::new(&resv_short)).unwrap_err();
    assert!(
        matches!(err_short, Error::Invalid(_)),
        "shorted lumped_port must return Error::Invalid, got {err_short:?}"
    );
}

#[test]
fn fr33_driven_solver_backends_and_factor_backend_logging() {
    let g = build_coupled_feedline_resonator_mesh();
    let exchange = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let resolver = GeomResolver(&g);

    let make_spec = |solver: &str, blr_tol: f64, prom_tol: serde_json::Value| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({
            "freqs_hz": [5.0e9, 6.0e9],
            "prom_tol": prom_tol,
            "solver": solver,
            "blr_tol": blr_tol
        });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        for sheet in ["feed_trace", "res_pad1", "res_pad2"] {
            s.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
        }
        s.bcs.push(BcSpec {
            on: "port1_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "port2_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "port2", "Z_0": 50.0, "direction": [0.0, -1.0, 0.0] }),
        });
        s
    };

    // Baseline: auto (PROM)
    let res_auto = Ems.solve(&exchange, &make_spec("auto", 1e-6, json!(1e-3)), &mut Ctx::new(&resolver)).unwrap();
    let d_auto = DrivenPortData::of(&res_auto).unwrap();
    assert!(
        res_auto.log.iter().any(|l| l.contains("solver=auto") && l.contains("backend=")),
        "auto must log solver & backend: {:?}",
        res_auto.log
    );

    // Direct, LBLT, BLR, and AMS+FGMRES must match auto on S-parameters and log their backend
    for (solver_name, expected_tag, prom_tol) in [
        ("direct", "backend=", json!(1e-3)),
        ("lblt", "backend=", json!(1e-3)),
        ("blr", "backend=BlrNd", json!(1e-3)),
        ("ams_fgmres", "backend=AmsFgmres", json!(null)),
    ] {
        let res = Ems.solve(&exchange, &make_spec(solver_name, 1e-6, prom_tol), &mut Ctx::new(&resolver)).unwrap();
        let d = DrivenPortData::of(&res).unwrap();
        assert!(
            res.log.iter().any(|l| l.contains(&format!("solver={solver_name}")) && l.contains(expected_tag)),
            "{solver_name} log missing expected tag '{expected_tag}': {:?}",
            res.log
        );
        if matches!(solver_name, "blr" | "ams_fgmres") {
            assert_eq!(
                res.scalar("symbolic_count"),
                Some(1.0),
                "{solver_name} must reuse cached symbolic/topology across frequencies (hdm_solves = {})",
                d.hdm_solves
            );
        }
        let mut max_diff = 0.0_f64;
        for k in 0..d_auto.freqs_hz.len() {
            for p in 0..2 {
                for q in 0..2 {
                    let s0 = c(d_auto.s_matrix[k][p][q][0], d_auto.s_matrix[k][p][q][1]);
                    let s1 = c(d.s_matrix[k][p][q][0], d.s_matrix[k][p][q][1]);
                    max_diff = max_diff.max((s1 - s0).norm());
                }
            }
        }
        eprintln!("FR-33 driven solver={solver_name}: max |S - S_auto| = {max_diff:.3e}, log = {:?}", res.log);
        assert!(max_diff < 1e-3, "FR-33 solver={solver_name} S-matrix diff = {max_diff:.3e} >= 1e-3");
    }

    // Order-2 P2 AMS+FGMRES parity check (`AmsFgmresSolver::new_shifted_complex_p2` + `update_matrix`)
    let make_p2_spec = |solver: &str| -> ProblemSpec {
        let mut s = make_spec(solver, 1e-6, json!(null));
        s.order = 2;
        s
    };
    let res_p2_auto = Ems.solve(&exchange, &make_p2_spec("auto"), &mut Ctx::new(&resolver)).unwrap();
    let res_p2_ams = Ems.solve(&exchange, &make_p2_spec("ams_fgmres"), &mut Ctx::new(&resolver)).unwrap();
    assert_eq!(res_p2_ams.scalar("symbolic_count"), Some(1.0));
    assert!(
        res_p2_ams.log.iter().any(|l| l.contains("solver=ams_fgmres") && l.contains("backend=AmsFgmres")),
        "P2 ams_fgmres log: {:?}",
        res_p2_ams.log
    );
    let d_p2_auto = DrivenPortData::of(&res_p2_auto).unwrap();
    let d_p2_ams = DrivenPortData::of(&res_p2_ams).unwrap();
    let mut max_p2_diff = 0.0_f64;
    for k in 0..d_p2_auto.freqs_hz.len() {
        for p in 0..2 {
            for q in 0..2 {
                let s0 = c(d_p2_auto.s_matrix[k][p][q][0], d_p2_auto.s_matrix[k][p][q][1]);
                let s1 = c(d_p2_ams.s_matrix[k][p][q][0], d_p2_ams.s_matrix[k][p][q][1]);
                max_p2_diff = max_p2_diff.max((s1 - s0).norm());
            }
        }
    }
    eprintln!("FR-33 P2 driven solver=ams_fgmres: max |S - S_auto| = {max_p2_diff:.3e}, log = {:?}", res_p2_ams.log);
    assert!(max_p2_diff < 1e-3, "FR-33 P2 solver=ams_fgmres S-matrix diff = {max_p2_diff:.3e} >= 1e-3");

    // Validation: unknown solver name is rejected
    let err_bad =
        Ems.solve(&exchange, &make_spec("bogus_solver", 1e-6, json!(null)), &mut Ctx::new(&resolver)).unwrap_err();
    assert!(matches!(err_bad, Error::Invalid(_)), "unknown solver must return Error::Invalid, got {err_bad:?}");
}

#[test]
fn p1_driven_emits_order1_cell_fields_and_separates_hdm_vs_prom_residual() {
    let m = femcore::testkit::block(10.0e-3, 20.0e-3, 5.0e-3, 2, 3, 2);
    let exchange = Mesh::from_solver_mesh(&m).unwrap();
    let mut spec = ProblemSpec::new("ems", 1, "driven");
    spec.study.params = json!({
        "f_min": 8.0e9,
        "f_max": 9.0e9,
        "n_points": 5,
        "prom_tol": 1.0e-2,
        "max_hdm_solves": 1
    });
    spec.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    spec.bcs.push(BcSpec {
        on: "y0".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "p1", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] }),
    });
    spec.bcs.push(BcSpec {
        on: "y1".into(),
        kind: "lumped_port".into(),
        params: json!({ "name": "p2", "Z_0": 50.0, "direction": [0.0, 0.0, 1.0] }),
    });
    let res = Ems.solve(&exchange, &spec, &mut Ctx::new(&BlockResolver)).unwrap();
    assert_eq!(res.order, 1);
    let sol = &res.solutions[0];
    assert_eq!(sol.fields[0].values.len(), m.n_dofs(1));
    assert!(!sol.cell_fields.is_empty());
    for cf in &sol.cell_fields {
        assert_eq!(cf.nloc, 4, "P1 driven cell_field '{}' must have nloc=4", cf.name);
        assert_eq!(cf.re.len(), m.n_cells() * 4);
    }
    let diag = res.diagnostics.as_ref().unwrap();
    assert!(
        diag.max_algebraic_residual < 1.0e-10,
        "HDM algebraic residual should be machine-small even with 1 PROM anchor, got {:e}",
        diag.max_algebraic_residual
    );
    assert!(res.error_budget.as_ref().unwrap().model_truncation_rel.is_some());
}

#[test]
fn mixed_cpw_even_lumped_port_matches_simplex_polarity_and_width() {
    use femcore::mesh::mixed::MixedDiscretisation;
    use nyx_ems::{solve_driven, solve_driven_mixed, LumpedPortBc, Problem, Study};

    let mut m = Model::new_3d();
    let (w_box, l_tot, h_sub, h_air) = (400e-6, 560e-6, 200e-6, 200e-6);
    let (w_trace, s_gap, l_port) = (80e-6, 40e-6, 120e-6);
    let si = m.box_("si", (-w_box / 2.0, 0.0, -h_sub), (w_box / 2.0, l_tot, 0.0));
    let air = m.box_("air", (-w_box / 2.0, 0.0, 0.0), (w_box / 2.0, l_tot, h_air));
    let gl = m.rect("gl_2d", (-w_box / 2.0, 0.0), (-w_trace / 2.0 - s_gap, l_tot));
    let gr = m.rect("gr_2d", (w_trace / 2.0 + s_gap, 0.0), (w_box / 2.0, l_tot));
    let tr = m.rect("tr_2d", (-w_trace / 2.0, 0.0), (w_trace / 2.0, l_tot - l_port));
    let p_l = m.rect("p_l", (-w_trace / 2.0 - s_gap, 0.0), (-w_trace / 2.0, l_port));
    let p_r = m.rect("p_r", (w_trace / 2.0, 0.0), (w_trace / 2.0 + s_gap, l_port));
    let p1_both = m.union("p1_both_2d", &[p_l, p_r]);
    let p2_end = m.rect("p2_end_2d", (-w_trace / 2.0, l_tot - l_port), (w_trace / 2.0, l_tot));
    for (n, s) in [("gl", gl), ("gr", gr), ("tr", tr), ("p1_both", p1_both), ("p2_end", p2_end)] {
        m.sheet(n, s, 0.0);
    }
    m.overlay(&[("si", si), ("air", air)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(140e-6)).unwrap();

    let mut prob = Problem::new(
        Study::Driven {
            f_min: 6.0e9,
            f_max: 7.0e9,
            n_points: 2,
            freqs_hz: None,
            prom_tol: None,
            max_hdm_solves: 4,
            strict_prom_tol: false,
            seed_freqs_hz: Vec::new(),
            store_fields_at: Vec::new(),
            solver: "auto".into(),
            blr_tol: 1e-4,
            sweep_mode: "auto".into(),
            aaa_tol: 1e-3,
        },
        1,
    );
    if let Some(d) = g.domain("si") {
        prob.materials.set(d, "eps_r", 11.45);
    }
    if let Some(d) = g.domain("air") {
        prob.materials.set(d, "eps_r", 1.0);
    }
    for sh in ["gl", "gr", "tr"] {
        prob.pec.extend(g.boundary(sh));
    }
    prob.lumped_ports = vec![
        LumpedPortBc {
            name: "p1".into(),
            labels: g.boundary("p1_both"),
            z0: 50.0,
            direction: [1.0, 0.0, 0.0],
            complex_damping: false,
            mode: "cpw_even".into(),
        },
        LumpedPortBc {
            name: "p2".into(),
            labels: g.boundary("p2_end"),
            z0: 50.0,
            direction: [0.0, 1.0, 0.0],
            complex_damping: false,
            mode: "single".into(),
        },
    ];

    let res_s = solve_driven(&g.mesh, &prob).unwrap();
    let mdisc = MixedDiscretisation::from_simplex_mesh(&g.mesh).unwrap();
    let ex_mesh = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let res_m = solve_driven_mixed(&ex_mesh, &mdisc, &prob).unwrap();
    let d_s = DrivenPortData::of(&res_s).unwrap();
    let d_m = DrivenPortData::of(&res_m).unwrap();
    for k in 0..d_s.freqs_hz.len() {
        for p in 0..2 {
            for q in 0..2 {
                let s0 = c(d_s.s_matrix[k][p][q][0], d_s.s_matrix[k][p][q][1]);
                let s1 = c(d_m.s_matrix[k][p][q][0], d_m.s_matrix[k][p][q][1]);
                assert!(
                    (s0 - s1).norm() < 1e-10,
                    "mixed vs simplex S[{p}][{q}] at f={} mismatch: {s0:?} vs {s1:?}",
                    d_s.freqs_hz[k]
                );
            }
        }
    }
}

#[test]
fn mixed_port_validation_and_waveport_symmetry_parity() {
    use femcore::mesh::mixed::MixedDiscretisation;
    use nyx_ems::mixed_ops::{assemble_waveports_3d_mixed, validate_port_contacts_3d_mixed};
    use nyx_ems::{solve_driven, solve_driven_mixed, LumpedPortBc, Problem, Study, WavePortBc};

    // 1a. Reject completely PEC-shorted lumped port on MixedDiscretisation (`has_free_edge == false`)
    let mut m_short = Model::new_3d();
    let si_s = m_short.box_("si_box", (-500e-6, -500e-6, -200e-6), (500e-6, 500e-6, 0.0));
    let air_s = m_short.box_("air_box", (-500e-6, -500e-6, 0.0), (500e-6, 500e-6, 200e-6));
    let outer = m_short.rect("outer", (-300e-6, -300e-6), (300e-6, 300e-6));
    let inner = m_short.rect("inner", (-60e-6, -60e-6), (60e-6, 60e-6));
    let frame = m_short.difference("frame", outer, &[inner]);
    m_short.sheet("pec_frame", frame, 0.0);
    m_short.sheet("shorted_port", inner, 0.0);
    m_short.overlay(&[("si", si_s), ("air", air_s)]);
    let g_short = mesh_model(&m_short.list, &MeshPlan::simple(180e-6)).unwrap();
    let md_short = MixedDiscretisation::from_simplex_mesh(&g_short.mesh).unwrap();
    let mut p_short = Problem::new(
        Study::Driven {
            f_min: 5e9,
            f_max: 6e9,
            n_points: 2,
            freqs_hz: None,
            prom_tol: None,
            max_hdm_solves: 2,
            strict_prom_tol: false,
            seed_freqs_hz: Vec::new(),
            store_fields_at: Vec::new(),
            solver: "auto".into(),
            blr_tol: 1e-4,
            sweep_mode: "auto".into(),
            aaa_tol: 1e-3,
        },
        1,
    );
    p_short.pec = g_short.boundary("pec_frame");
    p_short.lumped_ports = vec![LumpedPortBc {
        name: "short_p".into(),
        labels: g_short.boundary("shorted_port"),
        z0: 50.0,
        direction: [0.0, 1.0, 0.0],
        complex_damping: false,
        mode: "single".into(),
    }];
    let err_short = validate_port_contacts_3d_mixed(&md_short, &p_short).unwrap_err();
    assert!(err_short.contains("shorted"), "unexpected error for shorted mixed port: {err_short}");

    // 1b. Reject explicit-PEC-bridged (-d to +d) lumped port on MixedDiscretisation
    let blk = femcore::testkit::block(1.0e-3, 1.0e-3, 1.0e-3, 2, 2, 2);
    let md_blk = MixedDiscretisation::from_simplex_mesh(&blk).unwrap();
    let mut p_bridge = Problem::new(p_short.study.clone(), 1);
    p_bridge.pec = vec![2, 3, 4]; // y0 bridges z0 (-d) to z1 (+d) along x=0 edge
    p_bridge.lumped_ports = vec![LumpedPortBc {
        name: "bridged".into(),
        labels: vec![1], // x0
        z0: 50.0,
        direction: [0.0, 0.0, 1.0],
        complex_damping: false,
        mode: "single".into(),
    }];
    let err_bridge = validate_port_contacts_3d_mixed(&md_blk, &p_bridge).unwrap_err();
    assert!(
        err_bridge.contains("explicit PEC edges directly connect"),
        "expected explicit PEC bridge error, got: {err_bridge}"
    );

    // 2. Mixed waveport canonical_plane_axes S21 == S12 parity & non-coplanar rejection
    let wg_mesh = femcore::testkit::block(22.86e-3, 12.0e-3, 10.16e-3, 4, 3, 2);
    let wg_mixed = MixedDiscretisation::from_simplex_mesh(&wg_mesh).unwrap();
    let wg_ex = Mesh::from_solver_mesh(&wg_mesh).unwrap();
    let mut p_wp = Problem::new(
        Study::Driven {
            f_min: 10.0e9,
            f_max: 10.0e9,
            n_points: 1,
            freqs_hz: None,
            prom_tol: None,
            max_hdm_solves: 2,
            strict_prom_tol: false,
            seed_freqs_hz: Vec::new(),
            store_fields_at: Vec::new(),
            solver: "auto".into(),
            blr_tol: 1e-4,
            sweep_mode: "auto".into(),
            aaa_tol: 1e-3,
        },
        1,
    );
    p_wp.materials.default.insert("eps_r".into(), 1.0);
    p_wp.waveports = vec![
        WavePortBc {
            labels: vec![2],
            name: "wp_in".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: false,
            direction: None,
        },
        WavePortBc {
            labels: vec![5],
            name: "wp_out".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: None,
            tem: false,
            interior: false,
            direction: None,
        },
    ];
    let res_s = solve_driven(&wg_mesh, &p_wp).unwrap();
    let res_m = solve_driven_mixed(&wg_ex, &wg_mixed, &p_wp).unwrap();
    let ds = DrivenPortData::of(&res_s).unwrap();
    let dm = DrivenPortData::of(&res_m).unwrap();
    for p in 0..2 {
        for q in 0..2 {
            let s0 = c(ds.s_matrix[0][p][q][0], ds.s_matrix[0][p][q][1]);
            let s1 = c(dm.s_matrix[0][p][q][0], dm.s_matrix[0][p][q][1]);
            assert!((s0 - s1).norm() < 1e-10, "mixed waveport S[{p}][{q}] mismatch: {s0:?} vs {s1:?}");
        }
    }
    let s21 = c(dm.s_matrix[0][1][0][0], dm.s_matrix[0][1][0][1]);
    let s12 = c(dm.s_matrix[0][0][1][0], dm.s_matrix[0][0][1][1]);
    assert!(s21.norm() > 0.98 && (s21 - s12).norm() < 1e-10, "mixed waveport S21={s21:?}, S12={s12:?}");

    // Non-coplanar waveport labels `[2, 3]` must be rejected on mixed just like simplex
    p_wp.waveports = vec![WavePortBc {
        labels: vec![2, 3],
        name: "bent".into(),
        mode: 1,
        n_eff_guess: None,
        z0_ohm: None,
        tem: false,
        interior: false,
        direction: None,
    }];
    let ned_wg = femcore::edge_mixed::NedMixed::new(&wg_mixed, 1);
    let err_copl = assemble_waveports_3d_mixed(&wg_mixed, &ned_wg, &p_wp, 10e9, 10e9).unwrap_err();
    assert!(err_copl.contains("coplanar"), "expected coplanar error, got: {err_copl}");
}

#[test]
fn driven_pml_split_and_ams_fgmres_zero_ruiz_match_direct() {
    use femcore::meshing::pml_box::{build_pml, PmlSpec};
    use femcore::props::{Pml, PmlCoord, PmlDir, PmlProfile};
    use nyx_ems::{solve_driven, solve_driven_mixed, LumpedPortBc, Problem, Study};
    use nyx_physics::{discretise, discretise_mixed};

    let phys_tet = femcore::testkit::block(12.0e-3, 18.0e-3, 6.0e-3, 2, 3, 2);
    let phys_work = femcore::adapt::work::SimplexMesh::<3> {
        points: (0..phys_tet.n_points())
            .map(|i| {
                let p = phys_tet.point(i);
                [p[0], p[1], p[2]]
            })
            .collect(),
        cells: phys_tet.cells.clone(),
        cell_label: phys_tet.cell_labels.clone(),
        facets: phys_tet.facets.clone(),
        facet_label: phys_tet.facet_labels.clone(),
    };
    let mut pml_spec = PmlSpec::<3>::uniform(0.0, 0);
    pml_spec.thickness = [[0.0, 0.0], [0.0, 0.0], [0.0, 4.0e-3]];
    pml_spec.layers = [[0, 0], [0, 0], [0, 2]];
    pml_spec.outer_label = Some(20);
    let pml_built = build_pml(&phys_work, &pml_spec).unwrap();
    let split_simplex = {
        use femcore::mesh::cells::CellType;
        let cm = &pml_built.mesh;
        let pts: Vec<f64> = cm.points.iter().flat_map(|p| p.iter().copied()).collect();
        let mut cells = Vec::new();
        let mut cell_labels = Vec::new();
        for c in 0..cm.n_cells() {
            let v = cm.cell(c);
            let lab = cm.label[c];
            match cm.types[c] {
                CellType::Tet => {
                    cells.extend_from_slice(v);
                    cell_labels.push(lab);
                }
                CellType::Prism => {
                    let min_pos = (0..6).min_by_key(|&i| v[i]).unwrap();
                    let mut p = if min_pos < 3 {
                        [v[0], v[1], v[2], v[3], v[4], v[5]]
                    } else {
                        [v[3], v[5], v[4], v[0], v[2], v[1]]
                    };
                    while p[0] != v[min_pos] {
                        p = [p[1], p[2], p[0], p[4], p[5], p[3]];
                    }
                    let tets = if p[1].min(p[5]) < p[2].min(p[4]) {
                        [[p[0], p[1], p[2], p[5]], [p[0], p[1], p[5], p[4]], [p[0], p[4], p[5], p[3]]]
                    } else {
                        [[p[0], p[1], p[2], p[4]], [p[0], p[2], p[5], p[4]], [p[0], p[4], p[5], p[3]]]
                    };
                    for t in tets {
                        cells.extend_from_slice(&t);
                        cell_labels.push(lab);
                    }
                }
                other => panic!("unexpected cell type {other:?}"),
            }
        }
        let mut facets = Vec::new();
        let mut facet_labels = Vec::new();
        for f in 0..cm.n_facets() {
            let fv = cm.facet(f);
            let fl = cm.facet_label[f];
            if fv.len() == 3 {
                facets.extend_from_slice(fv);
                facet_labels.push(fl);
            } else if fv.len() == 4 {
                if fv[0].min(fv[2]) < fv[1].min(fv[3]) {
                    facets.extend_from_slice(&[fv[0], fv[1], fv[2], fv[0], fv[2], fv[3]]);
                } else {
                    facets.extend_from_slice(&[fv[1], fv[2], fv[3], fv[1], fv[3], fv[0]]);
                }
                facet_labels.extend_from_slice(&[fl, fl]);
            }
        }
        let sm = femcore::mesh::SimplexMesh::new(3, pts, cells, cell_labels, facets, facet_labels);
        sm.check().unwrap();
        sm
    };
    let exchange = Mesh::D3(pml_built.mesh);
    assert!(discretise(&exchange).is_err(), "strict pure-simplex discretise must reject Prism cells");
    let sm = split_simplex;
    let md = discretise_mixed(&exchange).unwrap();

    let make_prob = |solver: &str, domains: &[i32]| -> Problem {
        let mut p = Problem::new(
            Study::Driven {
                f_min: 0.0,
                f_max: 0.0,
                n_points: 0,
                freqs_hz: Some(vec![16.0e9, 17.0e9]),
                prom_tol: None,
                max_hdm_solves: 2,
                strict_prom_tol: false,
                seed_freqs_hz: Vec::new(),
                store_fields_at: Vec::new(),
                solver: solver.into(),
                blr_tol: 1e-4,
                sweep_mode: "auto".into(),
                aaa_tol: 1e-3,
            },
            1,
        );
        p.materials.default.insert("eps_r".into(), 1.0);
        p.materials.default.insert("mu_r".into(), 1.0);
        for &dom in domains {
            if let Some((code, _)) = pml_spec.decode(dom) {
                if code[2] == 1 {
                    p.materials.pml.insert(
                        dom,
                        Pml {
                            x: PmlDir::Off,
                            y: PmlDir::Off,
                            z: PmlDir::Plus,
                            coord: PmlCoord::Cartesian,
                            profile: PmlProfile::KappaPolynomial { kappa_max: 2.0 },
                            order: 2.0,
                            strength: 3.5,
                            ..Default::default()
                        },
                    );
                }
            }
        }
        p.lumped_ports = vec![
            LumpedPortBc {
                name: "p1".into(),
                labels: vec![2], // y0 on physical block
                z0: 50.0,
                direction: [0.0, 0.0, 1.0],
                complex_damping: false,
                mode: "single".into(),
            },
            LumpedPortBc {
                name: "p2".into(),
                labels: vec![5], // y1 on physical block
                z0: 50.0,
                direction: [0.0, 0.0, 1.0],
                complex_damping: false,
                mode: "single".into(),
            },
        ];
        p
    };

    let d_s_dir = DrivenPortData::of(&solve_driven(&sm, &make_prob("direct", &sm.domain_labels())).unwrap()).unwrap();
    let res_s_ams = solve_driven(&sm, &make_prob("ams_fgmres", &sm.domain_labels())).unwrap();
    let d_s_ams = DrivenPortData::of(&res_s_ams).unwrap();
    assert_eq!(res_s_ams.scalar("symbolic_count"), Some(1.0));

    let d_m_dir =
        DrivenPortData::of(&solve_driven_mixed(&exchange, &md, &make_prob("direct", &md.domain_labels())).unwrap())
            .unwrap();
    let res_m_ams = solve_driven_mixed(&exchange, &md, &make_prob("ams_fgmres", &md.domain_labels())).unwrap();
    let d_m_ams = DrivenPortData::of(&res_m_ams).unwrap();
    assert_eq!(res_m_ams.scalar("symbolic_count"), Some(1.0));

    for k in 0..d_s_dir.freqs_hz.len() {
        for p in 0..2 {
            for q in 0..2 {
                let s0 = c(d_s_dir.s_matrix[k][p][q][0], d_s_dir.s_matrix[k][p][q][1]);
                let s1 = c(d_s_ams.s_matrix[k][p][q][0], d_s_ams.s_matrix[k][p][q][1]);
                let m0 = c(d_m_dir.s_matrix[k][p][q][0], d_m_dir.s_matrix[k][p][q][1]);
                let m1 = c(d_m_ams.s_matrix[k][p][q][0], d_m_ams.s_matrix[k][p][q][1]);
                assert!((s0 - s1).norm() < 1e-4, "simplex ams_fgmres PML S[{p}][{q}] diff: {s0:?} vs {s1:?}");
                assert!((m0 - m1).norm() < 1e-4, "mixed ams_fgmres PML S[{p}][{q}] diff: {m0:?} vs {m1:?}");
            }
        }
    }
}

#[test]
fn driven_prom_emits_passive_circuit_rom_matching_z_matrix() {
    use femcore::linalg::driver::dense_eigh;
    use femcore::linalg::prom::solve_dense_complex_multi;
    use nyx_ems::ibc::{jj_inv_l_tot, EPS0};
    use nyx_ems::{solve_driven, LumpedJjBc, LumpedPortBc, Problem, Study};

    let g = build_coupled_feedline_resonator_mesh();
    let freqs: Vec<f64> = (0..5).map(|k| 5.0e9 + 0.5e9 * (k as f64)).collect();
    let mut prob = Problem::new(
        Study::Driven {
            f_min: 5.0e9,
            f_max: 7.0e9,
            n_points: freqs.len(),
            freqs_hz: Some(freqs.clone()),
            prom_tol: Some(1e-4),
            max_hdm_solves: 6,
            strict_prom_tol: true,
            seed_freqs_hz: Vec::new(),
            store_fields_at: Vec::new(),
            solver: "direct".into(),
            blr_tol: 1e-4,
            sweep_mode: "auto".into(),
            aaa_tol: 1e-3,
        },
        1,
    );
    if let Some(d) = g.domain("si") {
        prob.materials.set(d, "eps_r", 11.45);
    }
    if let Some(d) = g.domain("air") {
        prob.materials.set(d, "eps_r", 1.0);
    }
    for sh in ["feed_trace", "res_pad1", "res_pad2"] {
        prob.pec.extend(g.boundary(sh));
    }
    let l_j = 10.0e-9;
    let (_, e_j_hz) = resolve_jj_l_and_ej(l_j, 0.0);
    prob.lumped_jj = vec![LumpedJjBc {
        labels: g.boundary("jj_sheet"),
        name: "jj1".into(),
        l_j,
        e_j_hz,
        c_j: 2.0e-15,
        e_l_hz: 0.0,
        phi_ext_rad: 0.0,
        n_g: 0.0,
        squid_asymmetry: None,
        direction: [0.0, 1.0, 0.0],
        formulation: "lumped".into(),
    }];
    prob.lumped_ports = vec![
        LumpedPortBc {
            name: "p1".into(),
            labels: g.boundary("port1_sheet"),
            z0: 50.0,
            direction: [0.0, 1.0, 0.0],
            complex_damping: false,
            mode: "single".into(),
        },
        LumpedPortBc {
            name: "p2".into(),
            labels: g.boundary("port2_sheet"),
            z0: 50.0,
            direction: [0.0, 1.0, 0.0],
            complex_damping: false,
            mode: "single".into(),
        },
    ];

    let res = solve_driven(&g.mesh, &prob).unwrap();
    let dpd = DrivenPortData::of(&res).unwrap();
    let rom = CircuitRom::of(&res).expect("driven PROM solve must emit passive CircuitRom");
    assert_eq!(rom.ports.len(), 3);
    assert_eq!(rom.ports[0].kind, "lumped_jj");
    assert_eq!(rom.ports[1].kind, "lumped_port");
    assert_eq!(rom.ports[2].kind, "lumped_port");

    let r = rom.k_r.len();
    assert!(r > 0 && rom.m_r.len() == r && rom.b_r.len() == r);

    let to_flat = |mat: &[Vec<f64>]| -> Vec<f64> {
        let mut flat = Vec::with_capacity(r * r);
        for row in mat {
            flat.extend_from_slice(row);
        }
        flat
    };
    let (m_eigs, _) = dense_eigh(&to_flat(&rom.m_r), r).unwrap();
    let (k_eigs, _) = dense_eigh(&to_flat(&rom.k_r), r).unwrap();
    assert!(m_eigs.iter().all(|&x| x > 0.0), "M_r must be strictly SPD: {m_eigs:?}");
    let k_max = k_eigs.iter().copied().fold(0.0_f64, f64::max).max(1.0);
    assert!(k_eigs.iter().all(|&x| x >= -1e-11 * k_max), "K_r must be PSD: {k_eigs:?}");
    if !rom.c_r.is_empty() {
        let (c_eigs, _) = dense_eigh(&to_flat(&rom.c_r), r).unwrap();
        let c_max = c_eigs.iter().copied().fold(0.0_f64, f64::max).max(1.0);
        assert!(c_eigs.iter().all(|&x| x >= -1e-11 * c_max), "C_r must be PSD: {c_eigs:?}");
    }

    // Reconstruct open-port impedance Z_open(omega) at [p1, p2] with linearized JJ restored and port load removed
    let mut k_lin = to_flat(&rom.k_r);
    let mut m_lin = to_flat(&rom.m_r);
    let mut c_open = if rom.c_r.is_empty() { vec![0.0; r * r] } else { to_flat(&rom.c_r) };
    let jj_inv_l = jj_inv_l_tot(l_j, 0.0);
    for a in 0..r {
        for b in 0..r {
            let b0a = rom.b_r[a][0];
            let b0b = rom.b_r[b][0];
            k_lin[a * r + b] += MU0 * jj_inv_l * b0a * b0b;
            m_lin[a * r + b] += (2.0e-15 / EPS0) * b0a * b0b;
            for p in 1..3 {
                let z0 = rom.ports[p].z0_ohm.unwrap();
                c_open[a * r + b] -= (MU0 * C0 / z0) * rom.b_r[a][p] * rom.b_r[b][p];
            }
        }
    }
    let rhs_ports: Vec<Vec<C>> = (1..3).map(|p| (0..r).map(|a| c(rom.b_r[a][p], 0.0)).collect()).collect();

    for (fi, &freq) in dpd.freqs_hz.iter().enumerate() {
        let omega = 2.0 * PI * freq;
        let k0 = omega / C0;
        let a_mat: Vec<C> = (0..(r * r)).map(|idx| c(k_lin[idx] - k0 * k0 * m_lin[idx], k0 * c_open[idx])).collect();
        let sol_cols = solve_dense_complex_multi(&a_mat, &rhs_ports, r).unwrap();
        let pref = c(0.0, omega * MU0);
        for p in 0..2 {
            for (q, sol_q) in sol_cols.iter().enumerate().take(2) {
                let b_dot: C = (0..r).map(|a| c(rom.b_r[a][1 + p], 0.0) * sol_q[a]).sum();
                let z_rom = pref * b_dot;
                let z_ref = c(dpd.z_matrix[fi][p][q][0], dpd.z_matrix[fi][p][q][1]);
                let rel_err = (z_rom - z_ref).norm() / z_ref.norm().max(1.0);
                assert!(
                    rel_err < 1e-4,
                    "freq {freq:.3e} Z[{p}][{q}] mismatch: rom={z_rom:?} ref={z_ref:?} rel={rel_err:.2e}"
                );
            }
        }
    }
}

#[test]
fn driven_mixed_lu_and_monotonic_ams_gcrodr_match_direct() {
    use nyx_ems::{solve_driven, Problem, Study, WavePortBc};

    let mesh = femcore::testkit::block(22.86e-3, 30.0e-3, 10.16e-3, 4, 5, 2);
    let freqs: Vec<f64> = (0..5).map(|k| 7.5e9 + 0.15e9 * k as f64).collect();

    let run = |solver_name: &str| {
        let mut prob = Problem::new(
            Study::Driven {
                f_min: freqs[0],
                f_max: *freqs.last().unwrap(),
                n_points: freqs.len(),
                freqs_hz: Some(freqs.clone()),
                prom_tol: None,
                max_hdm_solves: 5,
                strict_prom_tol: false,
                seed_freqs_hz: Vec::new(),
                store_fields_at: Vec::new(),
                solver: solver_name.into(),
                blr_tol: 1e-6,
                sweep_mode: "auto".into(),
                aaa_tol: 1e-3,
            },
            1,
        );
        prob.materials.set(1, "eps_r", 1.0);
        prob.waveports = vec![
            WavePortBc {
                labels: vec![2],
                name: "wp_in".into(),
                mode: 1,
                n_eff_guess: None,
                z0_ohm: None,
                tem: false,
                interior: false,
                direction: None,
            },
            WavePortBc {
                labels: vec![5],
                name: "wp_out".into(),
                mode: 1,
                n_eff_guess: None,
                z0_ohm: None,
                tem: false,
                interior: false,
                direction: None,
            },
        ];
        solve_driven(&mesh, &prob).expect(solver_name)
    };

    let r_dir = run("direct");
    let r_mix = run("mixed");
    let r_ams = run("ams_fgmres");

    assert_eq!(r_mix.scalar("symbolic_count"), Some(1.0));
    assert_eq!(r_ams.scalar("symbolic_count"), Some(1.0));
    assert_eq!(r_ams.diagnostics.as_ref().map(|d| d.solver_kind.as_str()), Some("AmsFgmres+GCRO-DR"));

    let d_dir = DrivenPortData::of(&r_dir).unwrap();
    let d_mix = DrivenPortData::of(&r_mix).unwrap();
    let d_ams = DrivenPortData::of(&r_ams).unwrap();
    for (tag, r) in [("direct", &r_dir), ("mixed", &r_mix), ("ams_fgmres", &r_ams)] {
        assert_eq!(
            r.solutions.len(),
            freqs.len(),
            "{tag}: expected {} solutions for <= 8 port-only freqs",
            freqs.len()
        );
        for (k, &f) in freqs.iter().enumerate() {
            assert_eq!(r.solutions[k].value, Some(f), "{tag}: solution[{k}].value mismatch");
        }
    }
    for k in 0..freqs.len() {
        for p in 0..2 {
            for q in 0..2 {
                let s0 = c(d_dir.s_matrix[k][p][q][0], d_dir.s_matrix[k][p][q][1]);
                let sm = c(d_mix.s_matrix[k][p][q][0], d_mix.s_matrix[k][p][q][1]);
                let sa = c(d_ams.s_matrix[k][p][q][0], d_ams.s_matrix[k][p][q][1]);
                assert!((s0 - sm).norm() < 1e-10, "mixed S mismatch at k={k}: {s0:?} vs {sm:?}");
                assert!((s0 - sa).norm() < 1e-5, "ams_gcrodr S mismatch at k={k}: {s0:?} vs {sa:?}");
            }
        }
    }
}

#[test]
fn driven_retains_port_fields_up_to_8_freqs_mixed_and_caps_above_8() {
    use femcore::mesh::MixedDiscretisation;
    use nyx_ems::{solve_driven, solve_driven_mixed, Problem, Study, WavePortBc};

    let sm = femcore::testkit::block(22.86e-3, 18.0e-3, 10.16e-3, 2, 3, 2);
    let md = MixedDiscretisation::from_simplex_mesh(&sm).unwrap();
    let ex = Mesh::from_solver_mesh(&sm).unwrap();

    let make = |freqs: Vec<f64>| {
        let mut prob = Problem::new(
            Study::Driven {
                f_min: freqs[0],
                f_max: *freqs.last().unwrap(),
                n_points: freqs.len(),
                freqs_hz: Some(freqs),
                prom_tol: None,
                max_hdm_solves: 12,
                strict_prom_tol: false,
                seed_freqs_hz: Vec::new(),
                store_fields_at: Vec::new(),
                solver: "direct".into(),
                blr_tol: 1e-6,
                sweep_mode: "auto".into(),
                aaa_tol: 1e-3,
            },
            1,
        );
        prob.materials.set(1, "eps_r", 1.0);
        prob.waveports = vec![
            WavePortBc {
                labels: vec![2],
                name: "wp_in".into(),
                mode: 1,
                n_eff_guess: None,
                z0_ohm: None,
                tem: false,
                interior: false,
                direction: None,
            },
            WavePortBc {
                labels: vec![5],
                name: "wp_out".into(),
                mode: 1,
                n_eff_guess: None,
                z0_ohm: None,
                tem: false,
                interior: false,
                direction: None,
            },
        ];
        prob
    };

    let freqs_3 = vec![7.5e9, 8.0e9, 8.5e9];
    let r_mix_3 = solve_driven_mixed(&ex, &md, &make(freqs_3.clone())).expect("mixed 3-freq solve");
    assert_eq!(r_mix_3.solutions.len(), 3);
    for (k, &f) in freqs_3.iter().enumerate() {
        assert_eq!(r_mix_3.solutions[k].value, Some(f));
    }

    let freqs_9: Vec<f64> = (0..9).map(|k| 7.5e9 + 0.1e9 * k as f64).collect();
    let r_cap = solve_driven(&sm, &make(freqs_9)).expect("simplex 9-freq solve");
    assert_eq!(r_cap.solutions.len(), 1);
}

#[test]
fn pr1_microstrip_lossless_conservation_and_waveport_z0_renormalization() {
    use femcore::mesh::mixed::MixedDiscretisation;
    use nyx_ems::{solve_driven, solve_driven_mixed, Problem, Study, WavePortBc};

    let freq_hz = 10.0e9;

    // 1. Lossless shielded microstrip (dielectric substrate + air + interior PEC strip, 2 ports):
    // verifies simplex + mixed exact lossless power conservation ||S11|^2 + |S21|^2 - 1| < 1e-10
    // for both tem=false and tem=true, plus Z_0 alias support.
    let mut m_ms = Model::new_3d();
    let sub = m_ms.box_("sub", (-1.0e-3, 0.0, -0.4e-3), (1.0e-3, 3.0e-3, 0.0));
    let air = m_ms.box_("air", (-1.0e-3, 0.0, 0.0), (1.0e-3, 3.0e-3, 0.8e-3));
    let strip_2d = m_ms.rect("strip_2d", (-0.25e-3, 0.0), (0.25e-3, 3.0e-3));
    m_ms.sheet("strip", strip_2d, 0.0);
    m_ms.overlay(&[("sub", sub), ("air", air)]);
    let g_ms = mesh_model(&m_ms.list, &MeshPlan::simple(0.35e-3)).expect("shielded microstrip mesh");
    let ex_ms = Mesh::from_solver_mesh(&g_ms.mesh).unwrap();
    let res_ms = GeomResolver(&g_ms);

    let mut ms_spec = ProblemSpec::new("ems", 2, "driven");
    ms_spec.study.params = json!({ "freqs_hz": [freq_hz] });
    ms_spec.materials.insert("sub".into(), MaterialAssign::Props([("eps_r".to_string(), 4.0)].into()));
    ms_spec.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    ms_spec.bcs.push(BcSpec { on: "strip".into(), kind: "pec".into(), params: json!({}) });
    ms_spec.bcs.push(BcSpec {
        on: "extreme(-y)".into(),
        kind: "waveport".into(),
        params: json!({ "name": "wp1", "mode": 1 }),
    });
    ms_spec.bcs.push(BcSpec {
        on: "extreme(+y)".into(),
        kind: "waveport".into(),
        params: json!({ "name": "wp2", "mode": 1 }),
    });
    let r_ms_sim = Ems.solve(&ex_ms, &ms_spec, &mut Ctx::new(&res_ms)).expect("lossless microstrip simplex");
    let d_ms_sim = DrivenPortData::of(&r_ms_sim).unwrap();
    let s11 = c(d_ms_sim.s_matrix[0][0][0][0], d_ms_sim.s_matrix[0][0][0][1]).norm_sqr();
    let s21 = c(d_ms_sim.s_matrix[0][1][0][0], d_ms_sim.s_matrix[0][1][0][1]).norm_sqr();
    assert!((s11 + s21 - 1.0).abs() < 1e-10, "lossless microstrip simplex power deficit = {}", s11 + s21 - 1.0);
    assert!(s21 > 0.9, "expected high transmission through lossless microstrip, got |S21|^2={s21}");

    // Mixed discretisation parity for lossless microstrip
    let md_ms = MixedDiscretisation::from_simplex_mesh(&g_ms.mesh).unwrap();
    let ctx_ms = Ctx::new(&res_ms);
    let prob_ms = nyx_ems::decode(&ms_spec, &ctx_ms).unwrap();
    let r_ms_mix = solve_driven_mixed(&ex_ms, &md_ms, &prob_ms).expect("lossless microstrip mixed");
    let d_ms_mix = DrivenPortData::of(&r_ms_mix).unwrap();
    let s11_m = c(d_ms_mix.s_matrix[0][0][0][0], d_ms_mix.s_matrix[0][0][0][1]).norm_sqr();
    let s21_m = c(d_ms_mix.s_matrix[0][1][0][0], d_ms_mix.s_matrix[0][1][0][1]).norm_sqr();
    assert!((s11_m + s21_m - 1.0).abs() < 1e-10, "lossless microstrip mixed power deficit = {}", s11_m + s21_m - 1.0);

    // Z_0 alias + partial overlap / duplicate mode rejection (PCBF-7, PCBF-1)
    let mut z0_alias_spec = ms_spec.clone();
    z0_alias_spec.bcs[1].params = json!({ "name": "wp1", "mode": 1, "Z_0": 50.0 });
    let r_z0_alias = Ems.solve(&ex_ms, &z0_alias_spec, &mut Ctx::new(&res_ms)).expect("waveport Z_0 alias");
    let d_z0_alias = DrivenPortData::of(&r_z0_alias).unwrap();
    assert!((d_z0_alias.z0_ohm[0][0][0] - 50.0).abs() < 1e-9, "Z_0 alias must set z0_ohm=50");

    let mut dup_spec = ms_spec.clone();
    dup_spec.bcs.push(BcSpec {
        on: "sub.ymin".into(),
        kind: "waveport".into(),
        params: json!({ "name": "wp_overlap", "mode": 1 }),
    });
    assert!(
        Ems.solve(&ex_ms, &dup_spec, &mut Ctx::new(&res_ms)).is_err(),
        "overlapping faces on different waveports with same mode must be rejected (PCBF-1)"
    );

    // 2. Square coax (tem=true): explicit z0_ohm triggers Kurokawa S-renormalization while
    // preserving |S11|^2 + |S21|^2 == 1, and z0_ohm=0 falls back to natural Z0_tem.
    let mut m_coax = Model::new_3d();
    let outer = m_coax.box_("outer", (-0.75e-3, -0.75e-3, 0.0), (0.75e-3, 0.75e-3, 3.0e-3));
    let inner = m_coax.box_("inner", (-0.33e-3, -0.33e-3, 0.0), (0.33e-3, 0.33e-3, 3.0e-3));
    let coax = m_coax.difference("coax", outer, &[inner]);
    m_coax.overlay(&[("coax", coax)]);
    let g_coax = mesh_model(&m_coax.list, &MeshPlan::simple(0.25e-3)).expect("coax mesh");
    let b1 = g_coax.boundary("outer.zmin");
    let b2 = g_coax.boundary("outer.zmax");

    let make_coax_prob = |z0_override: Option<f64>| {
        let mut p = Problem::new(
            Study::Driven {
                f_min: freq_hz,
                f_max: freq_hz,
                n_points: 1,
                freqs_hz: Some(vec![freq_hz]),
                prom_tol: None,
                max_hdm_solves: 2,
                strict_prom_tol: false,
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
            labels: b1.clone(),
            name: "p1".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: z0_override,
            tem: true,
            interior: false,
            direction: None,
        });
        p.waveports.push(WavePortBc {
            labels: b2.clone(),
            name: "p2".into(),
            mode: 1,
            n_eff_guess: None,
            z0_ohm: z0_override,
            tem: true,
            interior: false,
            direction: None,
        });
        p
    };

    let d_nat = DrivenPortData::of(&solve_driven(&g_coax.mesh, &make_coax_prob(None)).unwrap()).unwrap();
    let d_zero = DrivenPortData::of(&solve_driven(&g_coax.mesh, &make_coax_prob(Some(0.0))).unwrap()).unwrap();
    assert!(
        (d_nat.z0_ohm[0][0][0] - d_zero.z0_ohm[0][0][0]).abs() < 1e-9,
        "z0_ohm=0 must fall back to physical TEM Z0 ({} vs {})",
        d_zero.z0_ohm[0][0][0],
        d_nat.z0_ohm[0][0][0]
    );
    let d_renorm = DrivenPortData::of(&solve_driven(&g_coax.mesh, &make_coax_prob(Some(75.0))).unwrap()).unwrap();
    assert!((d_renorm.z0_ohm[0][0][0] - 75.0).abs() < 1e-9);
    let s11_r = c(d_renorm.s_matrix[0][0][0][0], d_renorm.s_matrix[0][0][0][1]).norm();
    let s21_r = c(d_renorm.s_matrix[0][1][0][0], d_renorm.s_matrix[0][1][0][1]).norm();
    assert!(s11_r > 0.15, "75-Ohm Kurokawa renormalization on ~43-Ohm coax must reflect (got |S11|={s11_r})");
    assert!((s11_r * s11_r + s21_r * s21_r - 1.0).abs() < 1e-10, "Kurokawa renormalization must conserve power");
}

#[test]
fn pr1_lumped_element_thevenin_radiation_symmetry_and_all_off_pml() {
    let g = build_coupled_feedline_resonator_mesh();
    let ex = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let res = GeomResolver(&g);

    let base_driven = |freq_hz: f64| {
        let mut s = ProblemSpec::new("ems", 1, "driven");
        s.study.params = json!({ "freqs_hz": [freq_hz] });
        s.materials.insert("si".into(), MaterialAssign::Props([("eps_r".to_string(), 11.45)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        for sheet in ["feed_trace", "res_pad1", "res_pad2"] {
            s.bcs.push(BcSpec { on: sheet.into(), kind: "pec".into(), params: json!({}) });
        }
        s.bcs.push(BcSpec {
            on: "port1_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0] }),
        });
        s.bcs.push(BcSpec {
            on: "port2_sheet".into(),
            kind: "lumped_port".into(),
            params: json!({ "name": "p2", "Z_0": 50.0, "direction": [0.0, -1.0, 0.0] }),
        });
        s
    };

    // 1. Parallel reactive (lossless) vs resistive lumped_element (PCBD-7)
    let mut s_react = base_driven(5.5e9);
    s_react.bcs.push(BcSpec {
        on: "jj_sheet".into(),
        kind: "lumped_element".into(),
        params: json!({ "name": "lc_par", "topology": "parallel", "r_ohm": 0.0, "l_h": 5.0e-9, "c_f": 50.0e-15, "direction": [0.0, 1.0, 0.0] }),
    });
    let r_react = Ems.solve(&ex, &s_react, &mut Ctx::new(&res)).expect("reactive parallel lumped_element");
    let d_react = DrivenPortData::of(&r_react).unwrap();
    let s11_re = c(d_react.s_matrix[0][0][0][0], d_react.s_matrix[0][0][0][1]).norm_sqr();
    let s21_re = c(d_react.s_matrix[0][1][0][0], d_react.s_matrix[0][1][0][1]).norm_sqr();
    assert!((s11_re + s21_re - 1.0).abs() < 1e-10, "reactive lumped_element must be lossless");

    for (topo, r_ohm, l_h, c_f) in [("parallel", 2000.0, 8.0e-9, 35.0e-15), ("series", 10.0, 8.0e-9, 1.0e-11)] {
        let mut s_lossy = base_driven(5.5e9);
        s_lossy.bcs.push(BcSpec {
            on: "jj_sheet".into(),
            kind: "lumped_element".into(),
            params: json!({ "name": "rlc", "topology": topo, "r_ohm": r_ohm, "l_h": l_h, "c_f": c_f, "direction": [0.0, 1.0, 0.0] }),
        });
        let r_l = Ems.solve(&ex, &s_lossy, &mut Ctx::new(&res)).expect("lossy lumped_element in driven");
        let d_l = DrivenPortData::of(&r_l).unwrap();
        let sum = c(d_l.s_matrix[0][0][0][0], d_l.s_matrix[0][0][0][1]).norm_sqr()
            + c(d_l.s_matrix[0][1][0][0], d_l.s_matrix[0][1][0][1]).norm_sqr();
        assert!(sum <= 1.0 + 1e-10, "{topo} lossy lumped_element must remain passive (got {sum})");

        let mut cav_le = ProblemSpec::new("ems", 1, "cavity");
        cav_le.study.params = json!({ "n_modes": 2, "f_search": 5.5e9, "f_min": 1.0e9 });
        cav_le.materials = s_lossy.materials.clone();
        cav_le.bcs = s_lossy.bcs.clone();
        cav_le.bcs.retain(|b| b.kind != "lumped_port");
        let r_cav = Ems.solve(&ex, &cav_le, &mut Ctx::new(&res)).expect("lumped_element in cavity");
        assert!(
            r_cav.scalar("Q1").is_some_and(|q| q > 0.0 && q.is_finite()),
            "cavity + resistive {topo} lumped_element needs finite Q"
        );
    }

    // 2. Thevenin v_source / z_source (including z_source = 0.0) on lumped_port (PCBD-8)
    for zs in [Some(75.0), Some(0.0)] {
        let mut s_th = base_driven(5.5e9);
        s_th.bcs[3].params = json!({
            "name": "p1", "Z_0": 50.0, "direction": [0.0, 1.0, 0.0],
            "v_source": 2.0, "v_source_phase_deg": 30.0, "z_source": zs.unwrap()
        });
        let r_th = Ems.solve(&ex, &s_th, &mut Ctx::new(&res)).expect("Thevenin lumped_port driven");
        assert!(DrivenPortData::of(&r_th).is_some());
    }

    // 3. radiation ABC (PCBF-14), 3D y=0 symmetry (PCBD-4), and Cartesian all-Off PML error (PCBC-2)
    let blk = femcore::testkit::block(22.86e-3, 12.0e-3, 10.16e-3, 4, 4, 2);
    let blk_ex = Mesh::from_solver_mesh(&blk).unwrap();
    let mut s_rad_drv = ProblemSpec::new("ems", 2, "driven");
    s_rad_drv.study.params = json!({ "freqs_hz": [10.0e9] });
    s_rad_drv.materials.insert("guide".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    s_rad_drv.bcs.push(BcSpec { on: "y0".into(), kind: "waveport".into(), params: json!({ "name": "in", "mode": 1 }) });
    s_rad_drv.bcs.push(BcSpec { on: "y1".into(), kind: "radiation".into(), params: json!({}) });
    let r_rad = Ems.solve(&blk_ex, &s_rad_drv, &mut Ctx::new(&BlockResolver)).expect("radiation ABC in driven");
    let d_rad = DrivenPortData::of(&r_rad).unwrap();
    let s11_rad = c(d_rad.s_matrix[0][0][0][0], d_rad.s_matrix[0][0][0][1]).norm();
    assert!(s11_rad < 0.2, "matched first-order radiation ABC on WR-90 should absorb cleanly (|S11|={s11_rad})");

    // Dielectric-loaded TE101 resonator (eps_r=9 for y in [0, 8 mm], evanescent air buffer for y in [8, 18 mm])
    // with pmc_y symmetry plane at y=0 and first-order radiation ABC at y=18 mm -> underdamped finite-Q mode ~3.5 GHz.
    let mut m_rad = Model::new_3d();
    let d_slab = m_rad.box_("diel", (0.0, 0.0, 0.0), (22.86e-3, 8.0e-3, 10.16e-3));
    let a_buf = m_rad.box_("air", (0.0, 8.0e-3, 0.0), (22.86e-3, 18.0e-3, 10.16e-3));
    m_rad.overlay(&[("diel", d_slab), ("air", a_buf)]);
    let g_rad = mesh_model(&m_rad.list, &MeshPlan::simple(4.5e-3)).expect("dielectric-loaded rad cavity mesh");
    let ex_rad = Mesh::from_solver_mesh(&g_rad.mesh).unwrap();
    let res_rad = GeomResolver(&g_rad);

    let mut s_rad_cav = ProblemSpec::new("ems", 2, "cavity");
    s_rad_cav.study.params = json!({ "n_modes": 1, "f_search": 3.5e9, "symmetry": "pmc_y" });
    s_rad_cav.materials.insert("diel".into(), MaterialAssign::Props([("eps_r".to_string(), 9.0)].into()));
    s_rad_cav.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    s_rad_cav.bcs.push(BcSpec { on: "extreme(+y)".into(), kind: "radiation".into(), params: json!({}) });
    let r_rad_cav = Ems.solve(&ex_rad, &s_rad_cav, &mut Ctx::new(&res_rad)).expect("cavity with pmc_y + radiation");
    assert!(
        r_rad_cav.scalar("Q1").is_some_and(|q| q > 5.0 && q < 1e4 && q.is_finite()),
        "cavity with radiation + pmc_y needs finite Q: {:?}",
        r_rad_cav.scalars
    );

    let mut s_all_off = ProblemSpec::new("ems", 1, "cavity");
    s_all_off.study.params = json!({ "n_modes": 1, "f_search": 8.0e9 });
    s_all_off.materials.insert("guide".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
    s_all_off.bcs.push(BcSpec {
        on: "guide".into(),
        kind: "pml".into(),
        params: json!({ "x": "off", "y": "off", "z": "off" }),
    });
    let err_off = Ems.solve(&blk_ex, &s_all_off, &mut Ctx::new(&BlockResolver)).unwrap_err().to_string();
    assert!(err_off.contains("off"), "expected Cartesian all-Off PML error, got: {err_off}");
}

#[test]
fn w4_driven_lossy_substrate_sigma_varies_as_1_over_f() {
    use femcore::material::Library;
    use std::collections::BTreeMap;
    use std::sync::Arc;

    let eps0 = 1.0 / (MU0 * C0 * C0);
    let mut m = Model::new_3d();
    let f1 = m.box_("sub_feed1", (-1.0e-3, 0.0, -0.4e-3), (1.0e-3, 0.5e-3, 0.0));
    let s_loss = m.box_("sub_loss", (-1.0e-3, 0.5e-3, -0.4e-3), (1.0e-3, 2.5e-3, 0.0));
    let f2 = m.box_("sub_feed2", (-1.0e-3, 2.5e-3, -0.4e-3), (1.0e-3, 3.0e-3, 0.0));
    let air = m.box_("air", (-1.0e-3, 0.0, 0.0), (1.0e-3, 3.0e-3, 0.8e-3));
    let strip_2d = m.rect("strip_2d", (-0.25e-3, 0.0), (0.25e-3, 3.0e-3));
    m.sheet("strip", strip_2d, 0.0);
    m.overlay(&[("sub_feed1", f1), ("sub_loss", s_loss), ("sub_feed2", f2), ("air", air)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(0.35e-3)).expect("microstrip mesh");
    let ex = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let res = GeomResolver(&g);

    let make_spec = |sub_props: MaterialAssign, study_params: serde_json::Value| {
        let mut s = ProblemSpec::new("ems", 2, "driven");
        s.study.params = study_params;
        s.materials.insert("sub_feed1".into(), MaterialAssign::Props([("eps_r".to_string(), 4.0)].into()));
        s.materials.insert("sub_feed2".into(), MaterialAssign::Props([("eps_r".to_string(), 4.0)].into()));
        s.materials.insert("sub_loss".into(), sub_props);
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        s.bcs.push(BcSpec { on: "strip".into(), kind: "pec".into(), params: json!({}) });
        s.bcs.push(BcSpec {
            on: "extreme(-y)".into(),
            kind: "waveport".into(),
            params: json!({ "name": "wp1", "mode": 1 }),
        });
        s.bcs.push(BcSpec {
            on: "extreme(+y)".into(),
            kind: "waveport".into(),
            params: json!({ "name": "wp2", "mode": 1 }),
        });
        s
    };

    let sigma = 10.0_f64;
    let s21_of = |r: &nyx_physics::SolveResult, idx: usize| {
        let d = DrivenPortData::of(r).unwrap();
        c(d.s_matrix[idx][1][0][0], d.s_matrix[idx][1][0][1]).norm()
    };

    // Multi-frequency direct sweep with bulk sigma = 10 S/m at 2 GHz and 9 GHz.
    let spec_sigma_hdm = make_spec(
        MaterialAssign::Props([("eps_r".to_string(), 4.0), ("sigma".to_string(), sigma)].into()),
        json!({ "freqs_hz": [2.0e9, 9.0e9], "sweep_mode": "uniform" }),
    );
    let r_sigma_hdm = Ems.solve(&ex, &spec_sigma_hdm, &mut Ctx::new(&res)).expect("sigma hdm sweep");

    // PROM sweep spanning 2..=9 GHz (8 points => indices 0 and 7 are 2 GHz and 9 GHz).
    let spec_sigma_prom = make_spec(
        MaterialAssign::Props([("eps_r".to_string(), 4.0), ("sigma".to_string(), sigma)].into()),
        json!({ "f_min": 2.0e9, "f_max": 9.0e9, "n_points": 8, "prom_tol": 1e-4, "sweep_mode": "prom" }),
    );
    let r_sigma_prom = Ems.solve(&ex, &spec_sigma_prom, &mut Ctx::new(&res)).expect("sigma prom sweep");

    // Single-frequency sigma runs (matching port template frequency) and exact equivalent eps_r_im = sigma / (2*pi*f*eps0).
    let r_sigma_2g = Ems
        .solve(
            &ex,
            &make_spec(
                MaterialAssign::Props([("eps_r".to_string(), 4.0), ("sigma".to_string(), sigma)].into()),
                json!({ "freqs_hz": [2.0e9] }),
            ),
            &mut Ctx::new(&res),
        )
        .unwrap();
    let r_sigma_9g = Ems
        .solve(
            &ex,
            &make_spec(
                MaterialAssign::Props([("eps_r".to_string(), 4.0), ("sigma".to_string(), sigma)].into()),
                json!({ "freqs_hz": [9.0e9] }),
            ),
            &mut Ctx::new(&res),
        )
        .unwrap();
    let eps_im_2g = sigma / (2.0 * PI * 2.0e9 * eps0);
    let eps_im_9g = sigma / (2.0 * PI * 9.0e9 * eps0);
    let r_ref_2g = Ems
        .solve(
            &ex,
            &make_spec(
                MaterialAssign::Props([("eps_r".to_string(), 4.0), ("eps_r_im".to_string(), eps_im_2g)].into()),
                json!({ "freqs_hz": [2.0e9] }),
            ),
            &mut Ctx::new(&res),
        )
        .unwrap();
    let r_ref_9g = Ems
        .solve(
            &ex,
            &make_spec(
                MaterialAssign::Props([("eps_r".to_string(), 4.0), ("eps_r_im".to_string(), eps_im_9g)].into()),
                json!({ "freqs_hz": [9.0e9] }),
            ),
            &mut Ctx::new(&res),
        )
        .unwrap();
    // Counter-check: freezing eps_r_im(2 GHz) at 9 GHz would over-dampen ~4.5x in nepers/m.
    let r_frozen_9g = Ems
        .solve(
            &ex,
            &make_spec(
                MaterialAssign::Props([("eps_r".to_string(), 4.0), ("eps_r_im".to_string(), eps_im_2g)].into()),
                json!({ "freqs_hz": [9.0e9] }),
            ),
            &mut Ctx::new(&res),
        )
        .unwrap();

    let (s21_sig1_2g, s21_sig1_9g) = (s21_of(&r_sigma_2g, 0), s21_of(&r_sigma_9g, 0));
    let (s21_sig_2g, s21_sig_9g) = (s21_of(&r_sigma_hdm, 0), s21_of(&r_sigma_hdm, 1));
    let (s21_ref_2g, s21_ref_9g) = (s21_of(&r_ref_2g, 0), s21_of(&r_ref_9g, 0));
    let (s21_prom_2g, s21_prom_9g) = (s21_of(&r_sigma_prom, 0), s21_of(&r_sigma_prom, 7));
    let s21_frozen_9g = s21_of(&r_frozen_9g, 0);

    assert!(
        (s21_sig1_2g - s21_ref_2g).abs() < 1e-11 && (s21_sig1_9g - s21_ref_9g).abs() < 1e-11,
        "single-frequency sigma must match exact eps''=sigma/(omega*eps0) to machine precision at 2 GHz ({s21_sig1_2g} vs {s21_ref_2g}) and 9 GHz ({s21_sig1_9g} vs {s21_ref_9g})"
    );
    assert!(
        (s21_sig_2g - s21_ref_2g).abs() < 2e-4 && (s21_sig_9g - s21_ref_9g).abs() < 2e-4,
        "uniform sigma sweep must track 1/f loss within waveport midband approximation at 2 GHz ({s21_sig_2g} vs {s21_ref_2g}) and 9 GHz ({s21_sig_9g} vs {s21_ref_9g})"
    );
    assert!(
        (s21_prom_2g - s21_ref_2g).abs() < 5e-3 && (s21_prom_9g - s21_ref_9g).abs() < 5e-3,
        "sigma PROM sweep must track 1/f loss accurately ({s21_prom_2g} vs {s21_ref_2g}, {s21_prom_9g} vs {s21_ref_9g})"
    );
    assert!(
        (s21_sig_9g - s21_frozen_9g).abs() > 0.05,
        "constant sigma at 9 GHz ({s21_sig_9g}) must strongly diverge from frozen 2 GHz eps_r_im ({s21_frozen_9g})"
    );

    // Optical dispersion branch clears microwave conductivity sigma unless explicitly overridden.
    let lib = Library::default()
        .with_texts(&BTreeMap::from([(
            "opt_plus_sigma".to_string(),
            "format = 2\nname = \"opt_plus_sigma\"\nreference_temperature = \"293.15 K\"\n\
             [electrical]\nconductivity = 1.0e4\nconductivity_unit = \"S/m\"\n\
             [optical]\nmodel = \"constant\"\nn = 2.0\nk = 0.0\n"
                .to_string(),
        )]))
        .expect("custom optical+sigma library");
    let mut ctx_opt = Ctx::new(&res);
    ctx_opt.library = Some(Arc::new(lib));
    ctx_opt.wavelength = Some(1.55e-6);

    let sub_loss_dom = res.domains("sub_loss").unwrap()[0];
    let spec_opt_clear = make_spec(MaterialAssign::Named("opt_plus_sigma".into()), json!({ "freqs_hz": [1.93e14] }));
    let mats_cleared = nyx_physics::decode::materials_by_label(&spec_opt_clear, &ctx_opt, &Ems.properties())
        .expect("decode optical material");
    assert!(
        mats_cleared.aniso.get(&sub_loss_dom).and_then(|a| a.electrical_conductivity.as_ref()).is_none()
            && mats_cleared.get(sub_loss_dom, "sigma").is_none_or(|v| v == 0.0),
        "active [optical] branch must clear microwave sigma when not overridden"
    );

    let spec_opt_override = make_spec(
        MaterialAssign::Override {
            material: "opt_plus_sigma".into(),
            euler_deg: None,
            overrides: [("sigma".to_string(), nyx_physics::PropValue::Scalar(42.0))].into(),
        },
        json!({ "freqs_hz": [1.93e14] }),
    );
    let mats_over = nyx_physics::decode::materials_by_label(&spec_opt_override, &ctx_opt, &Ems.properties())
        .expect("decode optical material with sigma override");
    assert!(
        (mats_over.get(sub_loss_dom, "sigma").unwrap_or(0.0) - 42.0).abs() < 1e-12,
        "explicit Override sigma must survive [optical] clearing"
    );
}

#[test]
fn w5_driven_store_fields_at_captures_snapshots_on_long_sweep() {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-1.0e-3, 0.0, -0.4e-3), (1.0e-3, 3.0e-3, 0.0));
    let air = m.box_("air", (-1.0e-3, 0.0, 0.0), (1.0e-3, 3.0e-3, 0.8e-3));
    let strip_2d = m.rect("strip_2d", (-0.25e-3, 0.0), (0.25e-3, 3.0e-3));
    m.sheet("strip", strip_2d, 0.0);
    m.overlay(&[("sub", sub), ("air", air)]);
    let g = mesh_model(&m.list, &MeshPlan::simple(0.35e-3)).expect("microstrip mesh");
    let ex = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let res = GeomResolver(&g);

    let make_sweep = |extra: Option<Vec<f64>>| {
        let mut s = ProblemSpec::new("ems", 2, "driven");
        let mut params = json!({
            "f_min": 2.0e9,
            "f_max": 12.0e9,
            "n_points": 11,
            "prom_tol": 1e-3,
        });
        if let Some(freqs) = extra {
            params["store_fields_at"] = json!(freqs);
        }
        s.study.params = params;
        s.materials.insert("sub".into(), MaterialAssign::Props([("eps_r".to_string(), 4.0)].into()));
        s.materials.insert("air".into(), MaterialAssign::Props([("eps_r".to_string(), 1.0)].into()));
        s.bcs.push(BcSpec { on: "strip".into(), kind: "pec".into(), params: json!({}) });
        s.bcs.push(BcSpec {
            on: "extreme(-y)".into(),
            kind: "waveport".into(),
            params: json!({ "name": "wp1", "mode": 1 }),
        });
        s.bcs.push(BcSpec {
            on: "extreme(+y)".into(),
            kind: "waveport".into(),
            params: json!({ "name": "wp2", "mode": 1 }),
        });
        s
    };

    let r_default = Ems.solve(&ex, &make_sweep(None), &mut Ctx::new(&res)).expect("default long sweep");
    assert_eq!(r_default.solutions.len(), 1, "empty store_fields_at on n_points > 8 should store 1 snapshot");

    // 11 points over [2 GHz, 12 GHz] step by 1 GHz; [3.2 GHz, 9.8 GHz] snaps to 3.0 GHz and 10.0 GHz.
    let r_explicit = Ems
        .solve(&ex, &make_sweep(Some(vec![3.2e9, 9.8e9])), &mut Ctx::new(&res))
        .expect("explicit store_fields_at long sweep");
    assert_eq!(r_explicit.solutions.len(), 2, "expected 2 stored snapshots for 2 requested frequencies");
    let freqs: Vec<f64> = r_explicit.solutions.iter().map(|s| s.value.expect("solution freq")).collect();
    assert!((freqs[0] - 3.0e9).abs() < 1e3, "expected 3.0 GHz nearest snapshot, got {:?}", freqs);
    assert!((freqs[1] - 10.0e9).abs() < 1e3, "expected 10.0 GHz nearest snapshot, got {:?}", freqs);
    assert!(r_explicit.solutions.iter().all(|s| !s.fields.is_empty()), "stored field snapshots must be non-empty");
}
