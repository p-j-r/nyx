// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 3 arbitrary-order 3D mechanics (`p = 4, 6, 8`) end-to-end gate tests.

use nyx_analysis::optomechanics::{optomechanics_with_meshes, OptomechanicsDomainMat, OptomechanicsOptions};
use nyx_engine::estimate::{
    analytical_cold_start_estimate_for_cells, chain_key_for_project, estimate, estimate_for_order, Row,
};
use nyx_engine::Engine;
use nyx_physics::{HpFieldSpace, HpModalData};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::path::PathBuf;

const BOX_LX: f64 = 1.0e-6;
const BOX_LY: f64 = 0.85e-6;
const BOX_LZ: f64 = 0.70e-6;
const BOX_E_PA: f64 = 169.0e9;
const BOX_NU: f64 = 0.28;
const BOX_RHO: f64 = 2329.0;

/// Converged Chan 2012 mirror-cell mechanical Gamma frequencies (Hz): breathing & next mode.
const CHAN_MECH_CONVERGED_GAMMA_HZ: [f64; 2] = [6.066234e9, 6.873290e9];

#[derive(Deserialize)]
struct PhotonicsDataset {
    chan2012_mirror_cell: ChanSection,
}

#[derive(Deserialize)]
struct ChanSection {
    period_m: f64,
    thickness_m: f64,
    width_m: f64,
    hole_along_m: f64,
    hole_across_m: f64,
    c11_pa: f64,
    c12_pa: f64,
    c44_pa: f64,
    rho_kg_m3: f64,
}

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("command `{name}` failed: {err}"))
}

fn side(z: f64) -> String {
    format!("outer & plane(z = {z:e})")
}

fn tmp_path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("nyx-hp-phase3-{}-{name}", std::process::id()))
}

fn load_chan_section() -> ChanSection {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("benchmarks")
        .join("validation")
        .join("photonics_benchmarks.json");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("failed to read {}: {e}", path.display()));
    let ds: PhotonicsDataset =
        serde_json::from_str(&text).unwrap_or_else(|e| panic!("failed to parse {}: {e}", path.display()));
    ds.chan2012_mirror_cell
}

/// Exact sorted eigenfrequencies (Hz) of an isotropic elastic box `[0, Lx] x [0, Ly] x [0, Lz]`
/// with sliding/roller symmetry BCs (`u . n = 0`, zero tangential traction) on all 6 faces.
fn exact_elastic_box_modes(lx: f64, ly: f64, lz: f64, e_pa: f64, nu: f64, rho: f64, count: usize) -> Vec<f64> {
    let mu = e_pa / (2.0 * (1.0 + nu));
    let lam = e_pa * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let c_l = ((lam + 2.0 * mu) / rho).sqrt();
    let c_t = (mu / rho).sqrt();

    let mut freqs = Vec::new();
    for nx in 0..=8usize {
        for ny in 0..=8usize {
            for nz in 0..=8usize {
                let active = usize::from(nx > 0) + usize::from(ny > 0) + usize::from(nz > 0);
                if active == 0 {
                    continue;
                }
                let k_over_pi = ((nx as f64 / lx).powi(2) + (ny as f64 / ly).powi(2) + (nz as f64 / lz).powi(2)).sqrt();
                freqs.push(0.5 * c_l * k_over_pi);
                for _ in 0..(active - 1) {
                    freqs.push(0.5 * c_t * k_over_pi);
                }
            }
        }
    }
    freqs.sort_by(f64::total_cmp);
    freqs.truncate(count);
    freqs
}

fn build_elastic_box_engine(order: u8, h: f64, n_modes: usize) -> Engine {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": format!("elastic_box_p{order}"), "dim": 3 }));
    call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [BOX_LX, BOX_LY, BOX_LZ] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    call(&mut e, "set_mesh", json!({ "h": h }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": order,
            "study_params": { "n_modes": n_modes, "f_search": 0.0 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({
            "physics": "sms",
            "region": "solid",
            "material": { "E": BOX_E_PA, "nu": BOX_NU, "rho": BOX_RHO }
        }),
    );
    let faces = [
        "outer & plane(x = 0)".to_string(),
        format!("outer & plane(x = {BOX_LX:e})"),
        "outer & plane(y = 0)".to_string(),
        format!("outer & plane(y = {BOX_LY:e})"),
        "outer & plane(z = 0)".to_string(),
        format!("outer & plane(z = {BOX_LZ:e})"),
    ];
    for face in &faces {
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
    e
}

fn build_chan2012_mechanics_engine(order: u8, h_si: f64, phase: f64, n_modes: usize) -> Engine {
    let c = load_chan_section();
    let (half_a, half_w, half_t) = (0.5 * c.period_m, 0.5 * c.width_m, 0.5 * c.thickness_m);
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "Chan 2012 mirror cell", "dim": 2 }));
    call(
        &mut e,
        "add_ellipse",
        json!({ "name": "hole", "center": [0.0, 0.0], "radii": [0.5 * c.hole_across_m, 0.5 * c.hole_along_m] }),
    );
    call(&mut e, "add_rect", json!({ "name": "strip", "min": [0.0, -half_a], "max": [half_w, half_a] }));
    call(&mut e, "add_difference", json!({ "name": "beam", "a": "strip", "b": ["hole"] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "si", "input": "beam" }] }));
    let n_layers = (half_t / h_si).round().max(1.0) as usize;
    let layers = vec![json!({ "thickness": half_t, "n": n_layers })];
    call(
        &mut e,
        "add_periodic",
        json!({ "sel_a": side(-half_a), "sel_b": side(half_a), "translation": [0.0, 0.0, c.period_m] }),
    );
    // Intentionally omit `geom_order` so `effective_geom_order` auto-resolves to `order`.
    call(&mut e, "set_mesh", json!({ "h": h_si, "sweep": layers, "sweep_axis": "Z", "curved": true }));
    let toml = format!(
        "format = 2\nname = \"beam_si\"\nkind = \"semiconductor\"\npoint_group = \"m-3m\"\ndensity = \"{} kg/m^3\"\nsource = \"Chan 2012\"\n\
         [elastic]\nclass = \"cubic\"\nunit = \"Pa\"\nc11 = {}\nc12 = {}\nc44 = {}\nsource = \"Chan 2012\"\n",
        c.rho_kg_m3, c.c11_pa, c.c12_pa, c.c44_pa
    );
    call(&mut e, "add_material", json!({ "name": "beam_si", "toml": toml }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": order,
            "study_params": { "n_modes": n_modes, "f_search": 2.0e9 }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "sms", "region": "si", "material": "beam_si" }));
    for plane in ["outer & plane(x = 0)", "zmin"] {
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "sms", "on": plane, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
    call(&mut e, "set_param", json!({ "name": "phase", "value": phase }));
    call(
        &mut e,
        "add_condition",
        json!({
            "physics": "sms",
            "on": side(half_a),
            "kind": "periodic",
            "params": { "dest": side(-half_a), "phase": "phase" }
        }),
    );
    e
}

fn sorted_mode_freqs(res: &nyx_physics::SolveResult) -> Vec<f64> {
    let mut freqs: Vec<f64> =
        res.solutions.iter().filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0]))).collect();
    freqs.sort_by(f64::total_cmp);
    freqs
}

fn max_rel_error(computed: &[f64], reference: &[f64]) -> f64 {
    computed.iter().zip(reference.iter()).map(|(c, r)| (c - r).abs() / r.abs()).fold(0.0_f64, f64::max)
}

fn cell_centroids_for_label(mesh: &femcore::mesh::MixedDiscretisation, label: i32, limit: usize) -> Vec<[f64; 3]> {
    let mut pts = Vec::new();
    for ci in 0..mesh.n_cells() {
        if mesh.cell_labels[ci] != label {
            continue;
        }
        let verts = mesh.cell(ci);
        let mut c = [0.0; 3];
        for &v in verts {
            let p = mesh.point(v as usize);
            c[0] += p[0];
            c[1] += p[1];
            c[2] += p[2];
        }
        let inv = 1.0 / (verts.len() as f64);
        pts.push([c[0] * inv, c[1] * inv, c[2] * inv]);
        if pts.len() >= limit {
            break;
        }
    }
    pts
}

#[test]
fn elastic_box_p4_and_p6_match_exact_frequencies() {
    let exact = exact_elastic_box_modes(BOX_LX, BOX_LY, BOX_LZ, BOX_E_PA, BOX_NU, BOX_RHO, 12);

    // p = 4 at h = 3.5e-7 (curved: true triggers auto geom_order=4 with sizing=None, verifying fixed-h log).
    let mut e4 = build_elastic_box_engine(4, 3.5e-7, 13);
    call(&mut e4, "set_mesh", json!({ "curved": true }));
    let mesh_job = e4.start_mesh().unwrap();
    e4.wait(mesh_job).unwrap();
    let mesh_log = e4.jobs().log(mesh_job);
    assert!(
        mesh_log.iter().any(|l| l.contains("high-order meshing: fixed h, geom_order=")),
        "expected fixed-h high-order meshing log line, got: {mesh_log:?}"
    );
    assert!(
        !mesh_log.iter().any(|l| l.contains("field order=1, ppw=12.000")),
        "misleading default ppw log must not appear for fixed-h meshing: {mesh_log:?}"
    );

    call(&mut e4, "solve_run", json!({}));
    let info4 = call(&mut e4, "result_info", json!({ "physics": "sms" }));
    assert_eq!(info4[0]["order"], json!(4));
    let (res4, _) = e4.result("sms").expect("sms p=4 result");
    let hp4 = HpModalData::of(res4).expect("hp_modes payload for p=4");
    assert_eq!(hp4.space, HpFieldSpace::H1);
    assert_eq!(hp4.order, 4);
    assert_eq!(hp4.n_comp, 3);
    assert!(hp4.solutions.len() >= 12);
    let freqs4 = sorted_mode_freqs(res4);
    let err4 = max_rel_error(&freqs4[..12], &exact);
    assert!(err4 < 2.5e-5, "p=4 elastic box max rel err {err4:e} >= 2.5e-5\nfreqs4={freqs4:?}\nexact={exact:?}");

    // Coarse p = 6 at h = 5.0e-7
    let mut e6 = build_elastic_box_engine(6, 5.0e-7, 13);
    e6.mesh_now().unwrap();
    call(&mut e6, "solve_run", json!({}));
    let info6 = call(&mut e6, "result_info", json!({ "physics": "sms" }));
    assert_eq!(info6[0]["order"], json!(6));
    let (res6, _) = e6.result("sms").expect("sms p=6 result");
    let hp6 = HpModalData::of(res6).expect("hp_modes payload for p=6");
    assert_eq!(hp6.space, HpFieldSpace::H1);
    assert_eq!(hp6.order, 6);
    assert_eq!(hp6.n_comp, 3);
    assert!(hp6.solutions.len() >= 12);
    let freqs6 = sorted_mode_freqs(res6);
    let err6 = max_rel_error(&freqs6[..12], &exact);
    assert!(err6 < 1e-6, "p=6 elastic box max rel err {err6:e} >= 1e-6\nfreqs6={freqs6:?}\nexact={exact:?}");
    eprintln!("elastic_box: p4 err={err4:.3e} (dofs={}), p6 err={err6:.3e} (dofs={})", res4.dofs, res6.dofs);
}

#[test]
fn chan2012_mechanics_curved_gamma_and_bloch_p4() {
    let mut e = build_chan2012_mechanics_engine(4, 90.0e-9, 0.0, 3);
    let built = call(&mut e, "mesh_build", json!({}));
    let curved = &built["mesh"]["report"]["curved"];
    let curved_cells = curved["cells"].as_u64().expect("mesh.report.curved.cells present");
    assert!(curved_cells > 0, "expected curved cells on Chan 2012 elliptical hole: {built}");
    assert_eq!(curved["geom_order"], json!(4), "expected auto-resolved geom_order=4: {built}");

    // Gamma (phase = 0.0)
    call(&mut e, "solve_run", json!({}));
    let (res_gamma, _) = e.result("sms").expect("Gamma result");
    let hp_gamma = HpModalData::of(res_gamma).expect("hp_modes at Gamma");
    assert_eq!(hp_gamma.space, HpFieldSpace::H1);
    assert_eq!(hp_gamma.order, 4);
    let f_gamma = sorted_mode_freqs(res_gamma);
    assert!(f_gamma.len() >= 3, "expected 3 modes at Gamma, got {f_gamma:?}");
    let err_gamma = max_rel_error(&f_gamma[1..3], &CHAN_MECH_CONVERGED_GAMMA_HZ);
    assert!(
        err_gamma < 1e-4,
        "Chan 2012 p=4 Gamma max rel err {err_gamma:e} >= 1e-4 (got {:?}, ref {CHAN_MECH_CONVERGED_GAMMA_HZ:?})",
        &f_gamma[1..3]
    );

    // Complex Bloch (phase = 0.7)
    call(&mut e, "set_param", json!({ "name": "phase", "value": 0.7 }));
    call(&mut e, "solve_run", json!({}));
    let (res_bloch, _) = e.result("sms").expect("Bloch result");
    let hp_bloch = HpModalData::of(res_bloch).expect("hp_modes at Bloch phase=0.7");
    assert!(!hp_bloch.vkey.is_empty(), "periodic vkey must be populated for Bloch solve");
    assert_eq!(hp_bloch.solutions.len(), res_bloch.solutions.len());
    for (i, sol) in hp_bloch.solutions.iter().enumerate() {
        assert!(!sol.im.is_empty(), "Bloch mode {i} must carry non-empty imaginary part");
        assert!(sol.im.iter().any(|v| v.abs() > 1e-6), "Bloch mode {i} imaginary part is zero");
        if let Some(ev) = res_bloch.solutions[i].eigenvalue {
            assert!(
                ev[1].abs() <= 1e-8 * ev[0].abs().max(1.0),
                "Bloch mode {i} violates Hermitian real-eigenvalue convergence: {ev:?}"
            );
        }
    }
    let f_bloch = sorted_mode_freqs(res_bloch);
    assert!(f_bloch.len() >= 3);
    assert!(f_bloch[0] > 1.0e8, "Bloch phase=0.7 must lift rigid-body mode above 100 MHz, got {f_bloch:?}");
    let distinct =
        f_bloch[1..3].iter().zip(f_gamma[1..3].iter()).any(|(fb, fg)| (fb - fg).abs() / fg.abs().max(1.0) > 1e-3);
    assert!(distinct, "Bloch frequencies {f_bloch:?} should differ from Gamma {f_gamma:?}");
    eprintln!(
        "chan2012_p4: curved_cells={curved_cells}, gamma={:?} (err={err_gamma:.3e}), bloch={f_bloch:?}",
        &f_gamma[1..3]
    );
}

#[test]
fn high_order_consumers_probe_integrate_h5_and_optomechanics() {
    // Part A: curved complex Bloch Chan 2012 p=4 consumers + HDF5 round-trip.
    let mut e = build_chan2012_mechanics_engine(4, 110.0e-9, 0.5, 2);
    let built = call(&mut e, "mesh_build", json!({}));
    assert!(built["mesh"]["report"]["curved"]["cells"].as_u64().unwrap_or(0) > 0, "{built}");
    call(&mut e, "solve_run", json!({}));

    let f_meta = call(&mut e, "field", json!({ "physics": "sms", "name": "ux" }));
    assert_eq!(f_meta["source"], json!("hp_modal"), "{f_meta}");
    assert_eq!(f_meta["order"], json!(4), "{f_meta}");
    assert_eq!(f_meta["complex"], json!(true), "{f_meta}");

    let model = e.model().unwrap().clone();
    let mixed = model.mixed_mesh();
    let si_label = model.labels().domains.iter().find(|d| d.name == "si").unwrap().id;
    let pts = cell_centroids_for_label(&mixed, si_label, 3);
    assert!(pts.len() >= 2, "expected at least 2 silicon cells for probe/line_cut");

    let pr_before = call(&mut e, "probe", json!({ "physics": "sms", "expr": "ux", "points": pts }));
    assert!(pr_before["inside"][0].as_bool().unwrap(), "centroid probe must lie inside mesh: {pr_before}");
    assert!(pr_before["values"][0].as_f64().unwrap().is_finite());
    assert!(pr_before["im"][0].as_f64().unwrap().is_finite());

    let lc =
        call(&mut e, "line_cut", json!({ "physics": "sms", "expr": "norm2(u)", "from": pts[0], "to": pts[1], "n": 5 }));
    let inside_count = lc["inside"].as_array().unwrap().iter().filter(|b| b.as_bool() == Some(true)).count();
    assert!(inside_count >= 2, "line_cut must sample interior points: {lc}");

    let int_vol_before = call(&mut e, "integrate", json!({ "physics": "sms", "expr": "norm2(u)", "region": "si" }));
    let vol_val = int_vol_before["value"].as_f64().unwrap();
    assert!(vol_val.is_finite() && vol_val > 0.0, "volume integral = {int_vol_before}");

    let int_bnd = call(&mut e, "integrate", json!({ "physics": "sms", "expr": "norm2(u)", "boundary": "zmin" }));
    let bnd_val = int_bnd["value"].as_f64().unwrap();
    assert!(bnd_val.is_finite() && bnd_val > 0.0, "boundary integral = {int_bnd}");

    #[cfg(feature = "hdf5")]
    {
        let h5_path = tmp_path("chan_bloch_p4.h5");
        let _ = std::fs::remove_file(&h5_path);
        call(&mut e, "export_results", json!({ "path": h5_path.to_str().unwrap() }));

        let (orig_res, _) = e.result("sms").unwrap();
        let orig_hp = HpModalData::of(orig_res).unwrap();
        let stored = nyx_engine::h5io::read_results(&h5_path).expect("read_results h5");
        assert!(stored.mixed_mesh.as_ref().expect("stored mixed_mesh").has_curved());
        let rt_res = stored.results.iter().find(|(k, _)| k == "sms").map(|(_, r)| r).expect("sms result in h5");
        let rt_hp = HpModalData::of(rt_res).expect("hp_modes in h5");
        assert_eq!(rt_hp.space, orig_hp.space);
        assert_eq!(rt_hp.order, orig_hp.order);
        assert_eq!(rt_hp.n_comp, orig_hp.n_comp);
        assert_eq!(rt_hp.cell_orders, orig_hp.cell_orders);
        assert_eq!(rt_hp.vkey, orig_hp.vkey);
        assert_eq!(rt_hp.solutions.len(), orig_hp.solutions.len());
        for (sa, sb) in rt_hp.solutions.iter().zip(&orig_hp.solutions) {
            assert_eq!(sa.re.len(), sb.re.len());
            assert_eq!(sa.im.len(), sb.im.len());
            for (x, y) in sa.re.iter().zip(&sb.re) {
                assert_eq!(x.to_bits(), y.to_bits());
            }
            for (x, y) in sa.im.iter().zip(&sb.im) {
                assert_eq!(x.to_bits(), y.to_bits());
            }
        }

        // Open results in a fresh Engine (exercises `same_mixed_mesh` on the curved p=4 mesh).
        let mut e2 = Engine::new();
        call(&mut e2, "open_results", json!({ "path": h5_path.to_str().unwrap() }));
        let pr_after = call(&mut e2, "probe", json!({ "physics": "sms", "expr": "ux", "points": pts }));
        let int_vol_after = call(&mut e2, "integrate", json!({ "physics": "sms", "expr": "norm2(u)", "region": "si" }));
        for i in 0..pts.len() {
            let re0 = pr_before["values"][i].as_f64().unwrap();
            let re1 = pr_after["values"][i].as_f64().unwrap();
            let im0 = pr_before["im"][i].as_f64().unwrap();
            let im1 = pr_after["im"][i].as_f64().unwrap();
            let scale = re0.abs().max(im0.abs()).max(1e-30);
            assert!((re1 - re0).abs() <= 1e-12 * scale, "probe re diff at {i}: {re0} vs {re1}");
            assert!((im1 - im0).abs() <= 1e-12 * scale, "probe im diff at {i}: {im0} vs {im1}");
        }
        let vol_after = int_vol_after["value"].as_f64().unwrap();
        assert!((vol_after - vol_val).abs() <= 1e-12 * vol_val, "integrate diff: {vol_val} vs {vol_after}");

        // Explicitly confirm non-empty `cell_orders` also round-trips cleanly in HDF5.
        let mut res_var = (**orig_res).clone();
        let mut hp_var = orig_hp.clone();
        hp_var.cell_orders = vec![4u8; mixed.n_cells()];
        res_var.extensions.as_mut().unwrap().hp_modes = Some(hp_var.clone());
        let var_path = tmp_path("chan_var_orders.h5");
        let _ = std::fs::remove_file(&var_path);
        nyx_engine::h5io::write_results_mixed(
            &var_path,
            e.project(),
            mixed.as_ref(),
            &BTreeMap::new(),
            &[("sms".to_string(), &res_var)],
            nyx_engine::h5io::FieldStorageLayout::L4ShuffleDeflatePacked,
            true,
            None,
            None,
        )
        .expect("write_results_mixed with cell_orders");
        let rt_var = nyx_engine::h5io::read_results(&var_path).expect("read var_orders h5");
        let rt_var_res =
            rt_var.results.iter().find(|(k, _)| k == "sms").map(|(_, r)| r).expect("sms result in var_orders h5");
        let rt_var_hp = HpModalData::of(rt_var_res).expect("hp_modes in var_orders h5");
        assert_eq!(rt_var_hp.cell_orders, hp_var.cell_orders);
        let _ = std::fs::remove_file(&h5_path);
        let _ = std::fs::remove_file(&var_path);
    }

    // Part B: end-to-end optomechanics coupling from order=4 mechanical SolveResult + optical mode SolveResult.
    let mut e_opt = Engine::new();
    call(&mut e_opt, "project_new", json!({ "title": "om_opt_box", "dim": 3 }));
    call(
        &mut e_opt,
        "add_box",
        json!({ "name": "outer_box", "min": [0.0, 0.0, 0.0], "max": [BOX_LX, BOX_LY, 1.4e-6] }),
    );
    call(&mut e_opt, "add_box", json!({ "name": "si_box", "min": [0.0, 0.0, 0.0], "max": [BOX_LX, BOX_LY, BOX_LZ] }));
    call(
        &mut e_opt,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "outer_box" }, { "name": "si", "input": "si_box" }] }),
    );
    call(&mut e_opt, "set_mesh", json!({ "h": 3.5e-7 }));
    call(
        &mut e_opt,
        "add_physics",
        json!({ "physics": "ems", "study": "cavity", "order": 2, "study_params": { "f_search": 1.0e14, "n_modes": 2 } }),
    );
    call(&mut e_opt, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    call(&mut e_opt, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": 12.1 } }));
    call(&mut e_opt, "mesh_build", json!({}));
    call(&mut e_opt, "solve_run", json!({}));
    let (opt_res, _) = e_opt.result("ems").unwrap();
    let opt_model = e_opt.model().unwrap();

    // Mechanical p=4 solid on the Si box with +z face free so z-breathing moves the Si/air interface.
    let mut e_mech = Engine::new();
    call(&mut e_mech, "project_new", json!({ "title": "om_mech_box_p4", "dim": 3 }));
    call(&mut e_mech, "add_box", json!({ "name": "si_box", "min": [0.0, 0.0, 0.0], "max": [BOX_LX, BOX_LY, BOX_LZ] }));
    call(&mut e_mech, "add_overlay", json!({ "regions": [{ "name": "si", "input": "si_box" }] }));
    call(&mut e_mech, "set_mesh", json!({ "h": 5.0e-7 }));
    call(
        &mut e_mech,
        "add_physics",
        json!({ "physics": "sms", "study": "eigenfrequency", "order": 4, "study_params": { "f_search": 0.0, "n_modes": 2 } }),
    );
    call(
        &mut e_mech,
        "set_material",
        json!({ "physics": "sms", "region": "si", "material": { "E": BOX_E_PA, "nu": BOX_NU, "rho": BOX_RHO } }),
    );
    for face in [
        "outer & plane(x = 0)".to_string(),
        format!("outer & plane(x = {BOX_LX:e})"),
        "outer & plane(y = 0)".to_string(),
        format!("outer & plane(y = {BOX_LY:e})"),
        "outer & plane(z = 0)".to_string(),
    ] {
        call(
            &mut e_mech,
            "add_condition",
            json!({ "physics": "sms", "on": face, "kind": "symmetry", "params": { "parity": "even" } }),
        );
    }
    call(&mut e_mech, "mesh_build", json!({}));
    call(&mut e_mech, "solve_run", json!({}));
    let (mech_res, _) = e_mech.result("sms").unwrap();
    let mech_model = e_mech.model().unwrap();
    assert_eq!(HpModalData::of(mech_res).unwrap().order, 4);

    let mut p_mat = [[0.0_f64; 6]; 6];
    p_mat[0][0] = -0.09;
    p_mat[1][1] = -0.09;
    p_mat[2][2] = -0.09;
    p_mat[0][1] = 0.017;
    p_mat[0][2] = 0.017;
    p_mat[1][0] = 0.017;
    p_mat[1][2] = 0.017;
    p_mat[2][0] = 0.017;
    p_mat[2][1] = 0.017;
    p_mat[3][3] = -0.051;
    p_mat[4][4] = -0.051;
    p_mat[5][5] = -0.051;
    let iso = |v: f64| [[v, 0.0, 0.0], [0.0, v, 0.0], [0.0, 0.0, v]];
    let opt_domain_names: BTreeMap<i32, String> =
        opt_model.labels().domains.iter().map(|d| (d.id, d.name.clone())).collect();
    let mech_domain_names: BTreeMap<i32, String> =
        mech_model.labels().domains.iter().map(|d| (d.id, d.name.clone())).collect();
    let mut opts = OptomechanicsOptions { opt_domain_names, mech_domain_names, ..Default::default() };
    opts.domain_materials.insert(
        "si".into(),
        OptomechanicsDomainMat { eps_r: iso(12.1), photoelastic: Some(p_mat), rho: BOX_RHO, ..Default::default() },
    );
    opts.domain_materials
        .insert("air".into(), OptomechanicsDomainMat { eps_r: iso(1.0), rho: 0.0, ..Default::default() });

    let om = optomechanics_with_meshes(opt_model.mesh(), opt_res, mech_model.mesh(), mech_res, &opts)
        .expect("optomechanics_with_meshes on p=4 mechanics");
    assert!(om.m_eff_kg.is_finite() && om.m_eff_kg > 0.0, "m_eff_kg = {}", om.m_eff_kg);
    assert!(om.g_pe_hz.is_finite() && om.g_pe_hz.abs() > 0.0, "g_pe_hz = {}", om.g_pe_hz);
    assert!(om.g_mb_hz.is_finite() && om.g_mb_hz.abs() > 0.0, "g_mb_hz = {}", om.g_mb_hz);
    eprintln!("optomechanics_p4: m_eff={:.3e} kg, g_pe={:.3e} Hz, g_mb={:.3e} Hz", om.m_eff_kg, om.g_pe_hz, om.g_mb_hz);
}

#[test]
fn unsupported_hp_requests_rejected_explicitly() {
    let assert_unsupported = |label: &str, err: nyx_physics::Error| {
        assert_eq!(err.code(), "unsupported", "{label}: expected unsupported error, got ({}) {err}", err.code());
    };

    // 1. order = 9 on 3D sms eigenfrequency
    let mut e1 = Engine::new();
    call(&mut e1, "project_new", json!({ "title": "bad_ord9", "dim": 3 }));
    call(&mut e1, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }));
    call(&mut e1, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    call(&mut e1, "set_mesh", json!({ "h": 0.5 }));
    call(&mut e1, "add_physics", json!({ "physics": "sms", "study": "eigenfrequency", "order": 9 }));
    call(
        &mut e1,
        "set_material",
        json!({ "physics": "sms", "region": "solid", "material": { "E": 169.0e9, "nu": 0.28, "rho": 2329.0 } }),
    );
    call(&mut e1, "mesh_build", json!({}));
    let err1 = e1.call("solve_run", &json!({})).expect_err("order=9 must be rejected");
    assert_unsupported("3D order=9 sms", err1);

    // 2. 2D order = 4 sms eigenfrequency
    let mut e2 = Engine::new();
    call(&mut e2, "project_new", json!({ "title": "bad_2d_p4", "dim": 2 }));
    call(&mut e2, "add_rect", json!({ "name": "plate", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    call(&mut e2, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "plate" }] }));
    call(&mut e2, "set_mesh", json!({ "h": 0.5 }));
    call(&mut e2, "add_physics", json!({ "physics": "sms", "study": "eigenfrequency", "order": 4 }));
    call(
        &mut e2,
        "set_material",
        json!({ "physics": "sms", "region": "solid", "material": { "E": 169.0e9, "nu": 0.28, "rho": 2329.0 } }),
    );
    call(&mut e2, "mesh_build", json!({}));
    let err2 = e2.call("solve_run", &json!({})).expect_err("2D order=4 sms eigenfrequency must be rejected");
    assert_unsupported("2D order=4 sms eigenfrequency", err2);

    // 3. 3D order = 4 sms static
    let mut e3 = Engine::new();
    call(&mut e3, "project_new", json!({ "title": "bad_static_p4", "dim": 3 }));
    call(&mut e3, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }));
    call(&mut e3, "add_overlay", json!({ "regions": [{ "name": "solid", "input": "box" }] }));
    call(&mut e3, "set_mesh", json!({ "h": 0.5 }));
    call(&mut e3, "add_physics", json!({ "physics": "sms", "study": "static", "order": 4 }));
    call(
        &mut e3,
        "set_material",
        json!({ "physics": "sms", "region": "solid", "material": { "E": 169.0e9, "nu": 0.28, "rho": 2329.0 } }),
    );
    call(
        &mut e3,
        "add_condition",
        json!({ "physics": "sms", "on": "outer & plane(x = 0)", "kind": "fixed", "params": {} }),
    );
    call(&mut e3, "mesh_build", json!({}));
    let err3 = e3.call("solve_run", &json!({})).expect_err("3D order=4 sms static must be rejected");
    assert_unsupported("3D order=4 sms static", err3);

    // 4. 3D order = 4 sms eigenfrequency with PML
    let mut e4 = Engine::new();
    call(&mut e4, "project_new", json!({ "title": "bad_pml_p4", "dim": 3 }));
    call(&mut e4, "add_box", json!({ "name": "all", "min": [0.0, 0.0, 0.0], "max": [2.0, 1.0, 1.0] }));
    call(&mut e4, "add_box", json!({ "name": "pml_box", "min": [1.0, 0.0, 0.0], "max": [2.0, 1.0, 1.0] }));
    call(
        &mut e4,
        "add_overlay",
        json!({ "regions": [{ "name": "solid", "input": "all" }, { "name": "pml_r", "input": "pml_box" }] }),
    );
    call(&mut e4, "set_mesh", json!({ "h": 0.5 }));
    call(&mut e4, "add_physics", json!({ "physics": "sms", "study": "eigenfrequency", "order": 4 }));
    for r in ["solid", "pml_r"] {
        call(
            &mut e4,
            "set_material",
            json!({ "physics": "sms", "region": r, "material": { "E": 169.0e9, "nu": 0.28, "rho": 2329.0 } }),
        );
    }
    call(
        &mut e4,
        "add_condition",
        json!({ "physics": "sms", "on": "pml_r", "kind": "pml", "params": { "x": "plus", "y": "off", "z": "off" } }),
    );
    call(&mut e4, "mesh_build", json!({}));
    let err4 = e4.call("solve_run", &json!({})).expect_err("3D order=4 sms eigenfrequency with PML must be rejected");
    assert_unsupported("3D order=4 sms eigenfrequency with PML", err4);
}

fn build_curved_cylinder_plate_engine(order: u8, h: f64, f_search: f64) -> Engine {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": format!("curved_cyl_p{order}"), "dim": 2 }));
    call(&mut e, "add_rect", json!({ "name": "outer", "min": [-1.0e-6, -1.0e-6], "max": [1.0e-6, 1.0e-6] }));
    call(&mut e, "add_circle", json!({ "name": "disk", "center": [0.0, 0.0], "r": 0.30e-6 }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "matrix", "input": "outer" }, { "name": "cyl", "input": "disk" }] }),
    );
    call(
        &mut e,
        "set_mesh",
        json!({
            "h": h,
            "physics_sizing": true,
            "curved": true,
            "sweep": [{ "thickness": 0.25e-6, "n": 1 }],
            "sweep_axis": "Z"
        }),
    );
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "sms",
            "study": "eigenfrequency",
            "order": order,
            "study_params": { "n_modes": 2, "f_search": f_search }
        }),
    );
    for r in ["matrix", "cyl"] {
        call(
            &mut e,
            "set_material",
            json!({ "physics": "sms", "region": r, "material": { "E": BOX_E_PA, "nu": BOX_NU, "rho": BOX_RHO } }),
        );
    }
    e
}

#[test]
fn order_aware_sizing_45deg_curving_and_memory_estimates() {
    // Use a coarse global h and low f_search so the 45-degree arc floor governs the 360-degree circle
    // and wave_size cleanly reflects ppw(4)=3.0 vs ppw(2)=6.0.
    let mut e2 = build_curved_cylinder_plate_engine(2, 0.6e-6, 4.0e9);
    let m2 = call(&mut e2, "mesh_build", json!({}));
    let c2 = m2["mesh"]["report"]["curved"]["cells"].as_u64().expect("p=2 mesh.report.curved.cells");
    assert!(
        m2["mesh"]["report"]["curved"].get("geom_order").is_none()
            || m2["mesh"]["report"]["curved"]["geom_order"].is_null(),
        "p=2 geom_order must stay absent: {m2}"
    );

    let mut e4 = build_curved_cylinder_plate_engine(4, 0.6e-6, 4.0e9);
    let m4 = call(&mut e4, "mesh_build", json!({}));
    let c4 = m4["mesh"]["report"]["curved"]["cells"].as_u64().expect("p=4 mesh.report.curved.cells");
    assert_eq!(m4["mesh"]["report"]["curved"]["geom_order"], json!(4), "p=4 auto geom_order: {m4}");
    assert!(c4 >= 8, "expected >= 8 curved cells around full 360-deg circle at 45-deg floor, got {c4}: {m4}");
    // Ensure legacy p=2 curving path retains its own quadratic report unchanged.
    assert!(c2 > 0, "p=2 curved cylinder should still curve: {m2}");

    let wave_of = |rep: &Value, name: &str| -> f64 {
        rep["mesh"]["report"]["domains"]
            .as_array()
            .unwrap()
            .iter()
            .find(|d| d["name"] == name)
            .and_then(|d| d["wave_size"].as_f64())
            .unwrap_or_else(|| panic!("missing wave_size for {name} in {rep}"))
    };
    let w2 = wave_of(&m2, "matrix");
    let w4 = wave_of(&m4, "matrix");
    let ratio = w4 / w2;
    assert!(
        (ratio - 2.0).abs() < 1e-6,
        "expected wave_size(p=4)/wave_size(p=2) == ppw(2)/ppw(4) == 2.0, got {ratio} (w2={w2}, w4={w4})"
    );

    // Direct-LU analytical cold-start DOF and RAM estimates for 3D sms p = 2, 4, 6, 8.
    let est_sms = |order: u8| {
        let mut p = e4.project().clone();
        p.physics[0].order = order;
        p.physics[0].study.params = json!({ "n_modes": 2, "f_search": 4.0e9, "solver": "direct" });
        analytical_cold_start_estimate_for_cells(&p, &["sms".into()], 3, 2_000).unwrap()
    };
    let s2 = est_sms(2);
    let s4 = est_sms(4);
    let s6 = est_sms(6);
    let s8 = est_sms(8);
    assert!(s2.is_direct_lu && s4.is_direct_lu && s6.is_direct_lu && s8.is_direct_lu);
    assert!(s2.dofs < s4.dofs && s4.dofs < s6.dofs && s6.dofs < s8.dofs, "dofs not monotonic");
    assert!(
        s2.typical_bytes < s4.typical_bytes
            && s4.typical_bytes < s6.typical_bytes
            && s6.typical_bytes < s8.typical_bytes,
        "typical_bytes not monotonic"
    );
    assert!(
        s2.conservative_bytes < s4.conservative_bytes
            && s4.conservative_bytes < s6.conservative_bytes
            && s6.conservative_bytes < s8.conservative_bytes,
        "conservative_bytes not monotonic"
    );

    // History row matching prefers exact order >= 3 and falls back cleanly otherwise.
    let mk = |order: u8, cells: u64, gb: f64| Row {
        chain: "sms".into(),
        dim: 3,
        cells,
        dofs: cells * 10,
        peak_working_set: (gb * 1e9) as u64,
        peak_commit: (gb * 1.2e9) as u64,
        seconds: 1.0,
        order,
    };
    let rows = [mk(2, 1_000, 0.2), mk(2, 4_000, 1.0), mk(4, 1_000, 2.5), mk(4, 4_000, 12.0)];
    let est_p4 = estimate_for_order(&rows, "sms", 3, 2_000, 4).unwrap();
    assert_eq!(est_p4.runs, 2);
    assert!(est_p4.bytes > 3_500_000_000, "p=4 fit should select p=4 rows, got {} B", est_p4.bytes);
    let est_p6 = estimate_for_order(&rows, "sms", 3, 2_000, 6).unwrap();
    assert_eq!(est_p6.runs, 4);
    assert_eq!(estimate(&rows, "sms", 3, 2_000).unwrap().runs, 4);

    // Confirm `Engine::size_preview` wires the order-aware history lookup cleanly.
    let chain = chain_key_for_project(e4.project(), &["sms".into()]);
    assert_eq!(chain, "sms");
    let hist = e4.history();
    for r in &rows {
        hist.add(Row { chain: chain.clone(), ..r.clone() });
    }
    hist.flush();
    let preview = e4
        .size_preview(e4.project().geometry.clone(), e4.project().mesh.clone())
        .expect("size_preview")
        .run()
        .expect("size_preview run");
    assert_eq!(preview.dim, 3);
    assert!(preview.cells > 0);
    let est_prev = preview.estimate.expect("seeded order-4 estimate on size_preview");
    assert_eq!(est_prev.runs, 2);
    eprintln!("sizing_and_est: c2={c2}, c4={c4}, w2={w2:.3e}, w4={w4:.3e}, ratio={ratio:.4}");
}
