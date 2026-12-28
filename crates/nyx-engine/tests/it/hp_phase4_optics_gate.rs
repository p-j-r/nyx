// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 4 arbitrary-order 3D optics (`p = 4`) end-to-end gate tests.

use nyx_analysis::optomechanics::{optomechanics_with_meshes, OptomechanicsDomainMat, OptomechanicsOptions};
use nyx_engine::Engine;
use nyx_physics::{HpFieldSpace, HpModalData, Mesh, Scalar, SolveResult};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::path::PathBuf;

/// Exact SI speed of light in vacuum (m/s).
const C0: f64 = 299_792_458.0;

/// First positive root of `d/dx [x j_1(x)] = 0` (TM11 mode of a PEC spherical cavity).
const SPHERE_R: f64 = 0.025;
const SPHERE_TM11_X: f64 = 2.743_707_269_992_269;

/// Converged `p = 4` (`h_si = 80 nm`) Chan 2012 optical X-point band-edge frequencies (Hz).
const CHAN_OPT_CONVERGED_X_HZ: [f64; 2] = [1.736_727_8e14, 2.062_589_5e14];

/// Silicon dielectric sphere Mie `TE_5` resonance parameters (`eps_r = 12.1019`, `l = 5`).
const DIEL_SPHERE_R_CORE: f64 = 0.025;
const DIEL_SPHERE_R_AIR: f64 = 0.070;
const DIEL_SPHERE_R_PML: f64 = 0.110;
const DIEL_SPHERE_EPS_R: f64 = 12.1019;
const DIEL_SPHERE_F_EXACT_HZ: f64 = 4_441_180_628.726_276;
const DIEL_SPHERE_Q_EXACT: f64 = 4_668.469_719_879_574;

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
    n_si: f64,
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

#[cfg(feature = "hdf5")]
fn tmp_path(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("nyx-hp-phase4-{}-{name}", std::process::id()))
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

fn exact_scalar_num(res: &SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find(|(n, _)| n == name).and_then(|(_, v)| match v {
        Scalar::Num(x) => Some(*x),
        Scalar::Text(_) => None,
    })
}

fn sorted_mode_freqs(res: &SolveResult) -> Vec<f64> {
    let mut freqs: Vec<f64> =
        res.solutions.iter().filter_map(|s| s.value.or_else(|| s.eigenvalue.map(|ev| ev[0]))).collect();
    freqs.sort_by(f64::total_cmp);
    freqs
}

fn max_rel_error(computed: &[f64], reference: &[f64]) -> f64 {
    computed.iter().zip(reference.iter()).map(|(c, r)| (c - r).abs() / r.abs()).fold(0.0_f64, f64::max)
}

fn median_f64(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let m = sorted.len();
    if m % 2 == 1 {
        sorted[m / 2]
    } else {
        0.5 * (sorted[m / 2 - 1] + sorted[m / 2])
    }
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

fn build_chan2012_optics_engine(order: u8, h_si: f64, phase: f64, n_modes: usize) -> Engine {
    let c = load_chan_section();
    let (half_a, half_w, half_t) = (0.5 * c.period_m, 0.5 * c.width_m, 0.5 * c.thickness_m);
    let air = 1.2e-6;
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "Chan 2012 optics cell", "dim": 2 }));
    call(&mut e, "add_rect", json!({ "name": "cell", "min": [0.0, -half_a], "max": [air, half_a] }));
    call(
        &mut e,
        "add_ellipse",
        json!({ "name": "hole", "center": [0.0, 0.0], "radii": [0.5 * c.hole_across_m, 0.5 * c.hole_along_m] }),
    );
    call(&mut e, "add_rect", json!({ "name": "strip", "min": [0.0, -half_a], "max": [half_w, half_a] }));
    call(&mut e, "add_difference", json!({ "name": "beam", "a": "strip", "b": ["hole"] }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "cell" }, { "name": "si", "input": "beam" }] }),
    );
    let layers = vec![
        json!({ "thickness": half_t, "n": (half_t / h_si).round().max(1.0) as usize }),
        json!({ "thickness": 0.2e-6, "n": 3, "fill": "air" }),
        json!({ "thickness": air - half_t - 0.2e-6, "n": 5, "fill": "air" }),
    ];
    call(&mut e, "add_size", json!({ "sel": "region(si)", "h": h_si }));
    call(
        &mut e,
        "add_periodic",
        json!({ "sel_a": side(-half_a), "sel_b": side(half_a), "translation": [0.0, 0.0, c.period_m] }),
    );
    call(&mut e, "set_mesh", json!({ "h": 2.5 * h_si, "sweep": layers, "sweep_axis": "Z", "curved": true }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": order,
            "study_params": { "f_search": 1.8e14, "n_modes": n_modes }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "si", "material": { "eps_r": c.n_si * c.n_si } }));
    call(&mut e, "add_condition", json!({ "physics": "ems", "on": "zmin", "kind": "pmc", "params": {} }));
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": side(half_a), "kind": "periodic", "params": { "dest": side(-half_a), "phase": phase } }),
    );
    e
}

#[test]
fn metal_sphere_p4_curved_accuracy_and_no_false_modes() {
    let f_tm11 = C0 * SPHERE_TM11_X / (2.0 * PI * SPHERE_R);
    let f_search = 0.9 * f_tm11;

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "PEC spherical cavity p4", "dim": 3 }));
    call(&mut e, "add_sphere", json!({ "name": "cavity", "center": [0.0, 0.0, 0.0], "r": SPHERE_R }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "cavity" }] }));
    call(&mut e, "set_mesh", json!({ "h": 0.012, "curved": true }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 4,
            "study_params": { "f_search": f_search, "n_modes": 4 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );

    let built = call(&mut e, "mesh_build", json!({}));
    assert_eq!(built["mesh"]["report"]["curved"]["geom_order"], json!(4), "{built}");
    assert!(built["mesh"]["report"]["curved"]["cells"].as_u64().unwrap_or(0) > 0, "{built}");

    call(&mut e, "solve_run", json!({}));
    let (res, _) = e.result("ems").expect("ems p=4 sphere result");
    let hp = HpModalData::of(res).expect("hp_modes attached");
    assert_eq!(hp.space, HpFieldSpace::HCurl);
    assert_eq!(hp.order, 4);
    assert_eq!(hp.n_comp, 1);
    assert_eq!(hp.solutions.len(), 4);
    assert!(res.scalar("static_dc_modes").is_none(), "unexpected static_dc_modes: {:?}", res.scalars);

    let freqs = sorted_mode_freqs(res);
    assert_eq!(freqs.len(), 4);
    assert!(freqs[0] > 0.9 * f_tm11, "spurious low mode detected: {freqs:?}");
    let err = max_rel_error(&freqs[..3], &[f_tm11; 3]);
    assert!(err < 1e-6, "metal_sphere p=4 TM11 rel err {err:.3e} >= 1e-6 (freqs={freqs:?}, ref={f_tm11:.6e})");
    eprintln!("metal_sphere_p4: dofs={}, tm11_err={err:.3e}, freqs={freqs:?}", res.dofs);
}

#[test]
fn chan2012_optics_p4_x_point_and_generic_bloch() {
    // X-point (phase = PI): real symmetric projected shift-invert path.
    let mut e_x = build_chan2012_optics_engine(4, 90.0e-9, PI, 4);
    let built = call(&mut e_x, "mesh_build", json!({}));
    assert_eq!(built["mesh"]["report"]["curved"]["geom_order"], json!(4), "{built}");
    assert!(built["mesh"]["report"]["curved"]["cells"].as_u64().unwrap_or(0) > 0, "{built}");

    call(&mut e_x, "solve_run", json!({}));
    let (res_x, _) = e_x.result("ems").expect("ems X-point result");
    let hp_x = HpModalData::of(res_x).expect("hp_modes at X-point");
    assert_eq!(hp_x.space, HpFieldSpace::HCurl);
    assert_eq!(hp_x.order, 4);
    assert!(res_x.scalar("static_dc_modes").is_none(), "unexpected static_dc_modes at X-point");
    if let Some(d) = res_x.diagnostics.as_ref() {
        assert!(d.solver_kind.contains("real"), "expected real solver path at phase=PI, got {}", d.solver_kind);
    }
    let f_x = sorted_mode_freqs(res_x);
    assert_eq!(f_x.len(), 4);
    assert!(f_x[0] > 1.5e14, "spurious low mode at X-point: {f_x:?}");
    let err_x = max_rel_error(&f_x[..2], &CHAN_OPT_CONVERGED_X_HZ);
    assert!(
        err_x < 2e-5,
        "Chan 2012 optics p=4 X-point err {err_x:.3e} >= 2e-5 (got {:?}, ref {CHAN_OPT_CONVERGED_X_HZ:?})",
        &f_x[..2]
    );

    // Generic Bloch (phase = 0.7): complex Hermitian path.
    let mut e_b = build_chan2012_optics_engine(4, 110.0e-9, 0.7, 4);
    call(&mut e_b, "mesh_build", json!({}));
    call(&mut e_b, "solve_run", json!({}));
    let (res_b, _) = e_b.result("ems").expect("ems Bloch result");
    let hp_b = HpModalData::of(res_b).expect("hp_modes at Bloch phase=0.7");
    assert_eq!(hp_b.space, HpFieldSpace::HCurl);
    assert_eq!(hp_b.order, 4);
    assert!(!hp_b.vkey.is_empty(), "periodic vkey must be populated for Bloch solve");
    assert!(res_b.scalar("static_dc_modes").is_none(), "unexpected static_dc_modes at Bloch phase=0.7");
    for (i, sol) in hp_b.solutions.iter().enumerate() {
        let re_max = sol.re.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let im_max = sol.im.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        assert!(
            !sol.im.is_empty() && im_max > 1e-6 * re_max.max(1e-30),
            "Bloch mode {i} missing imaginary part (re_max={re_max:.3e}, im_max={im_max:.3e})"
        );
        if let Some(ev) = res_b.solutions[i].eigenvalue {
            assert!(
                ev[1].abs() <= 1e-8 * ev[0].abs().max(1.0),
                "Bloch mode {i} violates Hermitian real eigenvalue: {ev:?}"
            );
        }
    }
    let f_b = sorted_mode_freqs(res_b);
    assert_eq!(f_b.len(), 4);
    assert!(f_b[0] > 1.0e14, "spurious low mode at Bloch phase=0.7: {f_b:?}");
    let shifted = f_b[..2].iter().zip(&f_x[..2]).any(|(fb, fx)| (fb - fx).abs() / fx > 1e-2);
    assert!(shifted, "Bloch phase=0.7 modes {f_b:?} should differ from X-point {f_x:?}");
    eprintln!("chan2012_optics_p4: x_err={err_x:.3e}, x={f_x:?}, bloch={f_b:?}");
}

#[test]
fn dielectric_sphere_p4_spherical_pml_mie_q() {
    let h_core = 0.010;
    let h_outer = 0.020;

    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "Silicon dielectric sphere Mie Q octant p4", "dim": 3 }));
    call(&mut e, "add_box", json!({ "name": "oct_box", "min": [0.0, 0.0, 0.0], "max": [0.12, 0.12, 0.12] }));
    call(&mut e, "add_sphere", json!({ "name": "core_sph", "center": [0.0, 0.0, 0.0], "r": DIEL_SPHERE_R_CORE }));
    call(&mut e, "add_sphere", json!({ "name": "air_sph", "center": [0.0, 0.0, 0.0], "r": DIEL_SPHERE_R_AIR }));
    call(&mut e, "add_intersect", json!({ "name": "core_oct", "ids": ["core_sph", "oct_box"] }));
    call(&mut e, "add_intersect", json!({ "name": "air_oct", "ids": ["air_sph", "oct_box"] }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "air_oct" }, { "name": "core", "input": "core_oct" }] }),
    );
    call(
        &mut e,
        "add_absorbing_layer",
        json!({
            "name": "pml",
            "coord": "Spherical",
            "mode": "Outward",
            "center": [0.0, 0.0, 0.0],
            "thickness": DIEL_SPHERE_R_PML - DIEL_SPHERE_R_AIR,
            "layers": 4,
            "grading": 2.0,
            "layer_grading": 1.0
        }),
    );
    call(&mut e, "add_size", json!({ "sel": "region(core)", "h": h_core }));
    call(&mut e, "set_mesh", json!({ "h": h_outer, "curved": true, "adapt_scale": 1.0 }));
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 4,
            "study_params": { "f_search": DIEL_SPHERE_F_EXACT_HZ, "n_modes": 8 }
        }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "core", "material": { "eps_r": DIEL_SPHERE_EPS_R, "mu_r": 1.0 } }),
    );
    call(
        &mut e,
        "set_material",
        json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0, "mu_r": 1.0 } }),
    );
    for plane in ["outer & plane(x = 0)", "outer & plane(y = 0)"] {
        call(&mut e, "add_condition", json!({ "physics": "ems", "on": plane, "kind": "pec", "params": {} }));
    }
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(z = 0)", "kind": "pmc", "params": {} }),
    );
    call(&mut e, "add_pml_conditions", json!({ "physics": "ems", "strength": 5.0, "auto_scale": false }));

    e.mesh_now().expect("mesh_now");
    let model = e.model().expect("model after mesh_now");
    let core_label = model.labels().domains.iter().find(|d| d.name == "core").expect("core domain").id;
    let Mesh::D3(cm) = model.mesh().as_ref() else { panic!("expected 3D mesh") };
    assert_eq!(cm.geom_order(), 4, "expected geom_order=4 preserved");
    let md = femcore::mesh::mixed::MixedDiscretisation::from_cell_mesh(cm).expect("mixed mesh");
    let core_vol: f64 = (0..md.n_cells())
        .filter(|&ci| md.cell_labels[ci] == core_label)
        .map(|ci| femcore::fem_mixed::IsoparametricCell::from_mesh(&md, ci).measure())
        .sum();
    let core_vol_exact = (1.0 / 8.0) * (4.0 / 3.0) * PI * DIEL_SPHERE_R_CORE.powi(3);
    let vol_err = (core_vol - core_vol_exact).abs() / core_vol_exact;
    assert!(vol_err < 5e-3, "core volume rel err {vol_err:.3e} >= 0.5%");

    call(&mut e, "solve_run", json!({}));
    let (res, _) = e.result("ems").expect("ems Mie Q result");
    let hp = HpModalData::of(res).expect("hp_modes attached");
    assert_eq!(hp.space, HpFieldSpace::HCurl);
    assert_eq!(hp.order, 4);
    assert!(res.scalar("static_dc_modes").is_none(), "unexpected static_dc_modes");

    let mut te5_f = Vec::new();
    let mut te5_q = Vec::new();
    for (j, sol) in res.solutions.iter().enumerate() {
        let f_re = sol.value.or_else(|| sol.eigenvalue.map(|ev| ev[0])).unwrap();
        let lf = exact_scalar_num(res, &format!("layer fraction {}", j + 1)).unwrap();
        let q = exact_scalar_num(res, &format!("Q{}", j + 1)).unwrap();
        let share_core = exact_scalar_num(res, &format!("share in core {}", j + 1))
            .or_else(|| exact_scalar_num(res, &format!("share in domain {core_label} {}", j + 1)))
            .unwrap();
        let f_rel = (f_re - DIEL_SPHERE_F_EXACT_HZ).abs() / DIEL_SPHERE_F_EXACT_HZ;
        if lf < 0.25 && f_rel < 0.008 && q > 2000.0 {
            assert!(share_core > 0.95, "TE5 mode {j} share_core={share_core} <= 0.95");
            te5_f.push(f_re);
            te5_q.push(q);
        } else {
            assert!(
                !(lf < 0.25 && (f_re < 0.7 * DIEL_SPHERE_F_EXACT_HZ || f_re > 1.3 * DIEL_SPHERE_F_EXACT_HZ)),
                "suspicious non-PML mode {j}: f={f_re:e}, Q={q}, lf={lf}"
            );
        }
    }
    assert_eq!(te5_q.len(), 3, "expected 3 TE_5 modes (m=0,2,4), got {te5_q:?} / {te5_f:?}");
    let f_med = median_f64(&te5_f);
    let q_med = median_f64(&te5_q);
    let f_err = (f_med - DIEL_SPHERE_F_EXACT_HZ).abs() / DIEL_SPHERE_F_EXACT_HZ;
    let q_err = (q_med - DIEL_SPHERE_Q_EXACT).abs() / DIEL_SPHERE_Q_EXACT;
    let q_worst = te5_q.iter().map(|&q| (q - DIEL_SPHERE_Q_EXACT).abs() / DIEL_SPHERE_Q_EXACT).fold(0.0_f64, f64::max);
    assert!(f_err < 1e-3, "TE5 freq rel err {f_err:.3e} >= 1e-3");
    assert!(q_err <= 2e-3, "TE5 Q median rel err {q_err:.3e} > 0.2% (Q_med={q_med:.3})");
    assert!(q_worst <= 2e-3, "TE5 Q worst rel err {q_worst:.3e} > 0.2% (te5_q={te5_q:?})");
    eprintln!("dielectric_sphere_p4: vol_err={vol_err:.3e}, f_err={f_err:.3e}, Q_med={q_med:.3} (err={q_err:.3e})");
}

#[test]
fn optomechanics_p4_optics_and_p4_mechanics_with_h5_roundtrip() {
    let c = load_chan_section();
    let r_cyl = 0.30e-6;
    let half_box = 0.70e-6;
    let h_slab = 0.22e-6;

    // Curved Si cylinder in air box: p=4 optical cavity (EMS).
    let mut e_opt = Engine::new();
    call(&mut e_opt, "project_new", json!({ "title": "om_opt_cyl_p4", "dim": 2 }));
    call(
        &mut e_opt,
        "add_rect",
        json!({ "name": "outer", "min": [-half_box, -half_box], "max": [half_box, half_box] }),
    );
    call(&mut e_opt, "add_circle", json!({ "name": "disk", "center": [0.0, 0.0], "r": r_cyl }));
    call(
        &mut e_opt,
        "add_overlay",
        json!({ "regions": [{ "name": "air", "input": "outer" }, { "name": "si", "input": "disk" }] }),
    );
    call(
        &mut e_opt,
        "set_mesh",
        json!({
            "h": 0.35e-6,
            "curved": true,
            "sweep": [{ "thickness": h_slab, "n": 1 }],
            "sweep_axis": "Z"
        }),
    );
    call(
        &mut e_opt,
        "add_physics",
        json!({ "physics": "ems", "study": "cavity", "order": 4, "study_params": { "f_search": 1.9e14, "n_modes": 2 } }),
    );
    call(&mut e_opt, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
    call(
        &mut e_opt,
        "set_material",
        json!({ "physics": "ems", "region": "si", "material": { "eps_r": c.n_si * c.n_si } }),
    );
    let m_opt = call(&mut e_opt, "mesh_build", json!({}));
    assert_eq!(m_opt["mesh"]["report"]["curved"]["geom_order"], json!(4), "{m_opt}");
    call(&mut e_opt, "solve_run", json!({}));

    // Matching curved Si cylinder: p=4 mechanical eigenfrequency (SMS), free lateral boundary.
    let mut e_mech = Engine::new();
    call(&mut e_mech, "project_new", json!({ "title": "om_mech_cyl_p4", "dim": 2 }));
    call(&mut e_mech, "add_circle", json!({ "name": "disk", "center": [0.0, 0.0], "r": r_cyl }));
    call(&mut e_mech, "add_overlay", json!({ "regions": [{ "name": "si", "input": "disk" }] }));
    call(
        &mut e_mech,
        "set_mesh",
        json!({
            "h": 0.20e-6,
            "curved": true,
            "sweep": [{ "thickness": h_slab, "n": 1 }],
            "sweep_axis": "Z"
        }),
    );
    let toml = format!(
        "format = 2\nname = \"beam_si\"\nkind = \"semiconductor\"\npoint_group = \"m-3m\"\ndensity = \"{} kg/m^3\"\nsource = \"Chan 2012\"\n\
         [elastic]\nclass = \"cubic\"\nunit = \"Pa\"\nc11 = {}\nc12 = {}\nc44 = {}\nsource = \"Chan 2012\"\n",
        c.rho_kg_m3, c.c11_pa, c.c12_pa, c.c44_pa
    );
    call(&mut e_mech, "add_material", json!({ "name": "beam_si", "toml": toml }));
    call(
        &mut e_mech,
        "add_physics",
        json!({ "physics": "sms", "study": "eigenfrequency", "order": 4, "study_params": { "f_search": 5.0e9, "n_modes": 2 } }),
    );
    call(&mut e_mech, "set_material", json!({ "physics": "sms", "region": "si", "material": "beam_si" }));
    let m_mech = call(&mut e_mech, "mesh_build", json!({}));
    assert_eq!(m_mech["mesh"]["report"]["curved"]["geom_order"], json!(4), "{m_mech}");
    call(&mut e_mech, "solve_run", json!({}));

    let (opt_res, _) = e_opt.result("ems").unwrap();
    let opt_model = e_opt.model().unwrap().clone();
    let (mech_res, _) = e_mech.result("sms").unwrap();
    let mech_model = e_mech.model().unwrap().clone();
    let orig_opt_hp = HpModalData::of(opt_res).unwrap().clone();
    let orig_mech_hp = HpModalData::of(mech_res).unwrap().clone();
    assert_eq!(orig_opt_hp.space, HpFieldSpace::HCurl);
    assert_eq!(orig_opt_hp.order, 4);
    assert_eq!(orig_mech_hp.space, HpFieldSpace::H1);
    assert_eq!(orig_mech_hp.order, 4);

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
        OptomechanicsDomainMat {
            eps_r: iso(c.n_si * c.n_si),
            photoelastic: Some(p_mat),
            rho: c.rho_kg_m3,
            ..Default::default()
        },
    );
    opts.domain_materials
        .insert("air".into(), OptomechanicsDomainMat { eps_r: iso(1.0), rho: 0.0, ..Default::default() });

    let om0 = optomechanics_with_meshes(opt_model.mesh(), opt_res, mech_model.mesh(), mech_res, &opts)
        .expect("optomechanics_with_meshes p=4 ems + p=4 sms");
    assert!(om0.m_eff_kg.is_finite() && om0.m_eff_kg > 0.0, "m_eff_kg={}", om0.m_eff_kg);
    assert!(om0.g_pe_hz.is_finite() && om0.g_pe_hz.abs() > 0.0, "g_pe_hz={}", om0.g_pe_hz);
    assert!(om0.g_mb_hz.is_finite() && om0.g_mb_hz.abs() > 0.0, "g_mb_hz={}", om0.g_mb_hz);

    #[cfg(feature = "hdf5")]
    {
        let si_opt_label = opt_model.labels().domains.iter().find(|d| d.name == "si").unwrap().id;
        let pts = cell_centroids_for_label(&opt_model.mixed_mesh(), si_opt_label, 3);
        let pr0 = call(&mut e_opt, "probe", json!({ "physics": "ems", "expr": "Ex", "points": pts }));
        let int0 = call(&mut e_opt, "integrate", json!({ "physics": "ems", "expr": "norm2(E)", "region": "si" }));
        let int0_v = int0["value"].as_f64().unwrap();
        assert!(int0_v.is_finite() && int0_v > 0.0, "int0={int0}");

        let opt_h5 = tmp_path("om_opt_p4.h5");
        let mech_h5 = tmp_path("om_mech_p4.h5");
        let _ = std::fs::remove_file(&opt_h5);
        let _ = std::fs::remove_file(&mech_h5);
        call(&mut e_opt, "export_results", json!({ "path": opt_h5.to_str().unwrap() }));
        call(&mut e_mech, "export_results", json!({ "path": mech_h5.to_str().unwrap() }));

        let rt_opt_st = nyx_engine::h5io::read_results(&opt_h5).expect("read opt h5");
        let rt_mech_st = nyx_engine::h5io::read_results(&mech_h5).expect("read mech h5");
        let rt_opt_mm = rt_opt_st.mixed_mesh.as_ref().expect("opt mixed_mesh in h5");
        let rt_mech_mm = rt_mech_st.mixed_mesh.as_ref().expect("mech mixed_mesh in h5");
        assert!(rt_opt_mm.has_curved(), "opt curved geometry lost in HDF5");
        assert!(rt_mech_mm.has_curved(), "mech curved geometry lost in HDF5");
        assert!(rt_opt_mm.ho_geom.as_ref().is_some_and(|h| !h.is_empty()), "opt ho_geom lost in HDF5");
        assert!(rt_mech_mm.ho_geom.as_ref().is_some_and(|h| !h.is_empty()), "mech ho_geom lost in HDF5");
        let opt_cm_rt = rt_opt_mm.to_cell_mesh::<3>().expect("opt to_cell_mesh");
        let mech_cm_rt = rt_mech_mm.to_cell_mesh::<3>().expect("mech to_cell_mesh");
        assert_eq!(opt_cm_rt.geom_order(), 4);
        assert_eq!(mech_cm_rt.geom_order(), 4);
        let opt_mesh_rt = Mesh::D3(opt_cm_rt);
        let mech_mesh_rt = Mesh::D3(mech_cm_rt);

        let rt_opt_res = rt_opt_st.results.iter().find(|(k, _)| k == "ems").map(|(_, r)| r).unwrap();
        let rt_mech_res = rt_mech_st.results.iter().find(|(k, _)| k == "sms").map(|(_, r)| r).unwrap();
        let assert_hp_exact = |label: &str, orig_hp: &HpModalData, rt_hp: &HpModalData| {
            assert_eq!(rt_hp.space, orig_hp.space, "{label}: space");
            assert_eq!(rt_hp.order, orig_hp.order, "{label}: order");
            assert_eq!(rt_hp.solutions.len(), orig_hp.solutions.len(), "{label}: n_solutions");
            for (sa, sb) in rt_hp.solutions.iter().zip(&orig_hp.solutions) {
                for (x, y) in sa.re.iter().zip(&sb.re) {
                    assert_eq!(x.to_bits(), y.to_bits(), "{label}: re bit mismatch");
                }
                for (x, y) in sa.im.iter().zip(&sb.im) {
                    assert_eq!(x.to_bits(), y.to_bits(), "{label}: im bit mismatch");
                }
            }
        };
        assert_hp_exact("ems", &orig_opt_hp, HpModalData::of(rt_opt_res).unwrap());
        assert_hp_exact("sms", &orig_mech_hp, HpModalData::of(rt_mech_res).unwrap());

        let mut e_opt2 = Engine::new();
        call(&mut e_opt2, "open_results", json!({ "path": opt_h5.to_str().unwrap() }));
        let pr1 = call(&mut e_opt2, "probe", json!({ "physics": "ems", "expr": "Ex", "points": pts }));
        let int1 = call(&mut e_opt2, "integrate", json!({ "physics": "ems", "expr": "norm2(E)", "region": "si" }));
        for i in 0..pts.len() {
            let v0 = pr0["values"][i].as_f64().unwrap();
            let v1 = pr1["values"][i].as_f64().unwrap();
            let scale = v0.abs().max(1e-30);
            assert!((v1 - v0).abs() <= 1e-11 * scale, "probe mismatch at {i}: {v0} vs {v1}");
        }
        let int1_v = int1["value"].as_f64().unwrap();
        assert!((int1_v - int0_v).abs() <= 1e-11 * int0_v, "integrate mismatch: {int0_v} vs {int1_v}");

        let om1 = optomechanics_with_meshes(&opt_mesh_rt, rt_opt_res, &mech_mesh_rt, rt_mech_res, &opts)
            .expect("optomechanics_with_meshes after h5 reload");
        let check_rel = |label: &str, a: f64, b: f64| {
            let scale = a.abs().max(1e-30);
            assert!((a - b).abs() <= 1e-11 * scale, "{label} mismatch after h5 roundtrip: {a} vs {b}");
        };
        check_rel("m_eff_kg", om0.m_eff_kg, om1.m_eff_kg);
        check_rel("g_pe_hz", om0.g_pe_hz, om1.g_pe_hz);
        check_rel("g_mb_hz", om0.g_mb_hz, om1.g_mb_hz);

        let _ = std::fs::remove_file(&opt_h5);
        let _ = std::fs::remove_file(&mech_h5);
    }
    eprintln!(
        "optomechanics_p4_ems_sms: m_eff={:.3e} kg, g_pe={:.3e} Hz, g_mb={:.3e} Hz",
        om0.m_eff_kg, om0.g_pe_hz, om0.g_mb_hz
    );
}

#[test]
fn ems_hp_unsupported_studies_and_bcs_rejected_cleanly() {
    let assert_unsupported = |label: &str, err: nyx_physics::Error| {
        assert_eq!(err.code(), "unsupported", "{label}: expected unsupported error, got ({}) {err}", err.code());
    };

    let make_box_ems = |study: &str, study_params: Value| -> Engine {
        let mut e = Engine::new();
        call(&mut e, "project_new", json!({ "title": format!("bad_ems_{study}"), "dim": 3 }));
        call(&mut e, "add_box", json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }));
        call(&mut e, "add_overlay", json!({ "regions": [{ "name": "air", "input": "box" }] }));
        call(&mut e, "set_mesh", json!({ "h": 0.5 }));
        call(
            &mut e,
            "add_physics",
            json!({ "physics": "ems", "study": study, "order": 4, "study_params": study_params }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "air", "material": { "eps_r": 1.0 } }));
        e
    };

    let mut e_driven =
        make_box_ems("driven", json!({ "f_min": 1.0e9, "f_max": 2.0e9, "n_points": 2, "solver": "ams_fgmres" }));
    call(&mut e_driven, "mesh_build", json!({}));
    assert_unsupported("ems order=4 driven ams_fgmres", e_driven.call("solve_run", &json!({})).unwrap_err());

    let mut e_modes = make_box_ems("modes", json!({ "freq": 1.0e9 }));
    call(&mut e_modes, "mesh_build", json!({}));
    assert_unsupported("ems order=4 modes", e_modes.call("solve_run", &json!({})).unwrap_err());

    let mut e_ams = make_box_ems("cavity", json!({ "f_search": 2.0e8, "n_modes": 1, "solver": "ams_jd" }));
    call(&mut e_ams, "mesh_build", json!({}));
    assert_unsupported("ems order=4 ams_jd", e_ams.call("solve_run", &json!({})).unwrap_err());

    for (bc_kind, params) in [
        ("surface_impedance", json!({ "R_s": 1.0e-3 })),
        ("sheet_2d", json!({ "model": "constant", "sigma_uu_re": 1.0e-3, "sigma_vv_re": 1.0e-3 })),
        ("radiation", json!({})),
    ] {
        let mut e_bc = make_box_ems("cavity", json!({ "f_search": 2.0e8, "n_modes": 1 }));
        call(
            &mut e_bc,
            "add_condition",
            json!({ "physics": "ems", "on": "outer & plane(x = 0)", "kind": bc_kind, "params": params }),
        );
        call(&mut e_bc, "mesh_build", json!({}));
        assert_unsupported(&format!("ems order=4 bc={bc_kind}"), e_bc.call("solve_run", &json!({})).unwrap_err());
    }
}
