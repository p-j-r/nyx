// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 7.7 high-order 3D (`p = 3..=8`) adjoint & modal sensitivity gate tests.
//!
//! Validates discrete adjoint / eigenvalue gradients on native mixed 3D `hp` meshes against
//! independent central finite differences across `dfs`, `sms` (elastic + piezo), and `ems`
//! (`cavity`, `bloch`, `driven`), plus negative `Error::Unsupported` guards.

use femcore::mesh::cells::{CellMesh, CellType};
use femcore::topology::{displace_mesh, ShapeVelocityField};
use nyx_dfs::Dfs;
use nyx_ems::Ems;
use nyx_physics::{
    BcSpec, Ctx, DesignParam, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, PropValue,
    SensitivityObjective, SensitivityRequest, StudySpec,
};
use nyx_sms::Sms;
use serde_json::json;
use std::collections::BTreeMap;

struct TableResolver {
    domains: BTreeMap<String, Vec<i32>>,
    boundaries: BTreeMap<String, Vec<i32>>,
}

impl TableResolver {
    fn new(doms: &[(&str, &[i32])], bcs: &[(&str, &[i32])]) -> Self {
        let domains = doms.iter().map(|&(k, v)| (k.to_string(), v.to_vec())).collect();
        let boundaries = bcs.iter().map(|&(k, v)| (k.to_string(), v.to_vec())).collect();
        Self { domains, boundaries }
    }
}

impl LabelResolver for TableResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        self.domains
            .get(region)
            .cloned()
            .ok_or_else(|| Error::invalid(format!("unknown domain '{region}' in test resolver")))
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        self.boundaries
            .get(selector)
            .cloned()
            .ok_or_else(|| Error::invalid(format!("unknown boundary '{selector}' in test resolver")))
    }
}

fn make_ctx(resolver: &dyn LabelResolver) -> Ctx<'_> {
    Ctx::new(resolver)
}

/// Builds a conforming `nx x ny x nz` `Hex` box `[0, lx] x [0, ly] x [0, lz]` with face labels
/// `1: -x, 2: +x, 3: -y, 4: +y, 5: -z, 6: +z` and cell domain label `dom_fn(i, j, k)`.
fn hex_box(
    nx: usize,
    ny: usize,
    nz: usize,
    lx: f64,
    ly: f64,
    lz: f64,
    dom_fn: impl Fn(usize, usize, usize) -> i32,
) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                cm.points.push([lx * (i as f64 / nx as f64), ly * (j as f64 / ny as f64), lz * (k as f64 / nz as f64)]);
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                cm.push_cell(
                    CellType::Hex,
                    &[
                        idx(i, j, k),
                        idx(i + 1, j, k),
                        idx(i + 1, j + 1, k),
                        idx(i, j + 1, k),
                        idx(i, j, k + 1),
                        idx(i + 1, j, k + 1),
                        idx(i + 1, j + 1, k + 1),
                        idx(i, j + 1, k + 1),
                    ],
                    dom_fn(i, j, k),
                );
            }
        }
    }
    for k in 0..nz {
        for j in 0..ny {
            cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
            cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1)], 2);
        }
    }
    for k in 0..nz {
        for i in 0..nx {
            cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
            cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
            cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
        }
    }
    Mesh::D3(cm)
}

/// Builds a mixed `Hex` + `Prism` box `[0, 2*lx] x [0, ly] x [0, lz]`: `x in [0, lx]` is 1 `Hex`
/// (domain 1), `x in [lx, 2*lx]` is 2 `Prism`s (domain 2). Face labels: `1: -x, 2: +x, 3: -y, 4: +y, 5: -z, 6: +z`.
fn mixed_hex_prism_box(lx: f64, ly: f64, lz: f64) -> Mesh {
    let mut cm = CellMesh::<3>::new();
    let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * 2 + j) * 3 + i) as u32 };
    for k in 0..=1 {
        for j in 0..=1 {
            for i in 0..=2 {
                cm.points.push([lx * i as f64, ly * j as f64, lz * k as f64]);
            }
        }
    }
    cm.push_cell(
        CellType::Hex,
        &[
            idx(0, 0, 0),
            idx(1, 0, 0),
            idx(1, 1, 0),
            idx(0, 1, 0),
            idx(0, 0, 1),
            idx(1, 0, 1),
            idx(1, 1, 1),
            idx(0, 1, 1),
        ],
        1,
    );
    cm.push_cell(
        CellType::Prism,
        &[idx(1, 0, 0), idx(2, 0, 0), idx(2, 1, 0), idx(1, 0, 1), idx(2, 0, 1), idx(2, 1, 1)],
        2,
    );
    cm.push_cell(
        CellType::Prism,
        &[idx(1, 0, 0), idx(2, 1, 0), idx(1, 1, 0), idx(1, 0, 1), idx(2, 1, 1), idx(1, 1, 1)],
        2,
    );
    cm.push_facet(&[idx(0, 0, 0), idx(0, 0, 1), idx(0, 1, 1), idx(0, 1, 0)], 1);
    cm.push_facet(&[idx(2, 0, 0), idx(2, 1, 0), idx(2, 1, 1), idx(2, 0, 1)], 2);
    cm.push_facet(&[idx(0, 0, 0), idx(1, 0, 0), idx(1, 0, 1), idx(0, 0, 1)], 3);
    cm.push_facet(&[idx(1, 0, 0), idx(2, 0, 0), idx(2, 0, 1), idx(1, 0, 1)], 3);
    cm.push_facet(&[idx(0, 1, 0), idx(0, 1, 1), idx(1, 1, 1), idx(1, 1, 0)], 4);
    cm.push_facet(&[idx(1, 1, 0), idx(1, 1, 1), idx(2, 1, 1), idx(2, 1, 0)], 4);
    cm.push_facet(&[idx(0, 0, 0), idx(0, 1, 0), idx(1, 1, 0), idx(1, 0, 0)], 5);
    cm.push_facet(&[idx(1, 0, 0), idx(2, 1, 0), idx(2, 0, 0)], 5);
    cm.push_facet(&[idx(1, 0, 0), idx(1, 1, 0), idx(2, 1, 0)], 5);
    cm.push_facet(&[idx(0, 0, 1), idx(1, 0, 1), idx(1, 1, 1), idx(0, 1, 1)], 6);
    cm.push_facet(&[idx(1, 0, 1), idx(2, 0, 1), idx(2, 1, 1)], 6);
    cm.push_facet(&[idx(1, 0, 1), idx(2, 1, 1), idx(1, 1, 1)], 6);
    Mesh::D3(cm)
}

fn stretch_vel(mesh: &Mesh, axis: usize, length: f64) -> ShapeVelocityField {
    let Mesh::D3(cm) = mesh else { panic!("expected 3D mesh") };
    let vertex_vel = cm
        .points
        .iter()
        .map(|p| {
            let mut v = [0.0; 3];
            v[axis] = p[axis] / length;
            v
        })
        .collect();
    ShapeVelocityField { dim: 3, vertex_vel, edge_mid_vel: Vec::new() }
}

fn assert_rel_fd(label: &str, got: f64, fd: f64, tol: f64) {
    let scale = got.abs().max(fd.abs());
    assert!(scale > 1e-30, "{label}: degenerate zero gradient (got={got:.6e}, fd={fd:.6e})");
    let rel = (got - fd).abs() / scale;
    eprintln!("{label}: adj={got:.10e}, fd={fd:.10e}, rel_err={rel:.3e}");
    assert!(rel < tol, "{label}: rel_err={rel:.3e} >= {tol:.3e} (adj={got:.10e}, fd={fd:.10e})");
}

fn props_mat(entries: &[(&str, f64)]) -> MaterialAssign {
    MaterialAssign::Props(entries.iter().map(|&(k, v)| (k.to_string(), v)).collect())
}

fn set_scalar_prop(spec: &mut ProblemSpec, region: &str, prop: &str, val: f64) {
    match spec.materials.get_mut(region).expect("region material") {
        MaterialAssign::Props(m) => {
            m.insert(prop.to_string(), val);
        }
        MaterialAssign::PropsTensor(m) => {
            m.insert(prop.to_string(), PropValue::Scalar(val));
        }
        other => panic!("unexpected material assign {other:?}"),
    }
}

#[test]
fn dfs_electrostatic_hp_sensitivity_matches_fd() {
    let mesh = mixed_hex_prism_box(0.5, 1.0, 1.0);
    let resolver = TableResolver::new(&[("d1", &[1]), ("d2", &[2])], &[("bot", &[5]), ("top", &[6])]);
    let mut spec = ProblemSpec::new("dfs", 3, "electrostatic");
    spec.materials.insert("d1".into(), props_mat(&[("eps_r", 2.0)]));
    spec.materials.insert("d2".into(), props_mat(&[("eps_r", 4.5)]));
    spec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "terminal".into(), params: json!({ "name": "t1" }) },
        BcSpec { on: "top".into(), kind: "ground".into(), params: json!({}) },
    ];
    let obj = SensitivityObjective::Capacitance { term_i: 0, term_j: 0, target_f: None };
    let dfs = Dfs;
    let mut ctx = make_ctx(&resolver);

    // MaterialScalar
    let req_m = SensitivityRequest::new(
        obj.clone(),
        vec![DesignParam::MaterialScalar { region: "d2".into(), property: "eps_r".into(), min: None, max: None }],
    );
    let rep_m = dfs.sensitivity(&mesh, &spec, &mut ctx, &req_m).unwrap();
    let h = 1e-4;
    let (mut sp, mut sm) = (spec.clone(), spec.clone());
    set_scalar_prop(&mut sp, "d2", "eps_r", 4.5 + h);
    set_scalar_prop(&mut sm, "d2", "eps_r", 4.5 - h);
    let jp = dfs.sensitivity(&mesh, &sp, &mut ctx, &req_m).unwrap().objective;
    let jm = dfs.sensitivity(&mesh, &sm, &mut ctx, &req_m).unwrap().objective;
    assert_rel_fd("dfs.electro.p3.MaterialScalar(eps_r)", rep_m.gradients[0][0], (jp - jm) / (2.0 * h), 1e-5);

    // TopologyDensity on mixed Prism domain d2 (2 cells)
    let r0 = vec![0.35, 0.72];
    let mk_topo = |d: Vec<f64>| DesignParam::TopologyDensity {
        domain: "d2".into(),
        filter_radius: 0.35,
        simp_penalty: 3.0,
        ramp_q: None,
        beta: 2.0,
        eta: 0.5,
        val_min: 1.5,
        val_max: 6.0,
        val_min_im: 0.0,
        val_max_im: 0.0,
        plasmon_damping: 0.0,
        property: None,
        initial_density: None,
        densities: d,
    };
    let req_t = SensitivityRequest::new(obj.clone(), vec![mk_topo(r0.clone())]);
    let rep_t = dfs.sensitivity(&mesh, &spec, &mut ctx, &req_t).unwrap();
    let ht = 1e-5;
    for j in 0..r0.len() {
        let (mut rp, mut rm) = (r0.clone(), r0.clone());
        rp[j] += ht;
        rm[j] -= ht;
        let jp = dfs
            .sensitivity(&mesh, &spec, &mut ctx, &SensitivityRequest::new(obj.clone(), vec![mk_topo(rp)]))
            .unwrap()
            .objective;
        let jm = dfs
            .sensitivity(&mesh, &spec, &mut ctx, &SensitivityRequest::new(obj.clone(), vec![mk_topo(rm)]))
            .unwrap()
            .objective;
        assert_rel_fd(
            &format!("dfs.electro.p3.TopologyDensity[{j}]"),
            rep_t.gradients[0][j],
            (jp - jm) / (2.0 * ht),
            1e-5,
        );
    }

    // ParamVar (z-stretch)
    let vel = stretch_vel(&mesh, 2, 1.0);
    let mut req_s =
        SensitivityRequest::new(obj, vec![DesignParam::ParamVar { name: "lz".into(), min: None, max: None }]);
    req_s.shape_velocities.insert("lz".into(), vel.clone());
    let rep_s = dfs.sensitivity(&mesh, &spec, &mut ctx, &req_s).unwrap();
    let hs = 1e-5;
    let mp = displace_mesh(&mesh, hs, &vel).unwrap();
    let mm = displace_mesh(&mesh, -hs, &vel).unwrap();
    let jp = dfs.sensitivity(&mp, &spec, &mut ctx, &req_s).unwrap().objective;
    let jm = dfs.sensitivity(&mm, &spec, &mut ctx, &req_s).unwrap().objective;
    assert_rel_fd("dfs.electro.p3.ParamVar(lz)", rep_s.gradients[0][0], (jp - jm) / (2.0 * hs), 1e-5);
}

#[test]
fn dfs_heat_and_conduction_hp_sensitivity_matches_fd() {
    let mesh = hex_box(1, 1, 2, 1.0, 1.0, 1.0, |_, _, k| if k == 0 { 1 } else { 2 });
    let resolver = TableResolver::new(&[("d1", &[1]), ("d2", &[2])], &[("bot", &[5]), ("top", &[6])]);
    let dfs = Dfs;
    let mut ctx = make_ctx(&resolver);

    // HeatStationary: TargetTemperature(p_norm = 4.0)
    let mut hspec = ProblemSpec::new("dfs", 3, "heat_stationary");
    hspec.materials.insert("d1".into(), props_mat(&[("k", 2.0), ("Q", 500.0)]));
    hspec.materials.insert("d2".into(), props_mat(&[("k", 5.0), ("Q", 1200.0)]));
    hspec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "temperature".into(), params: json!({ "value": 300.0 }) },
        BcSpec { on: "top".into(), kind: "convection".into(), params: json!({ "h": 12.0, "t_ext": 290.0 }) },
    ];
    let hobj = SensitivityObjective::TargetTemperature { domain: None, target_k: None, p_norm: Some(4.0) };
    let req_k = SensitivityRequest::new(
        hobj.clone(),
        vec![DesignParam::MaterialScalar { region: "d1".into(), property: "k".into(), min: None, max: None }],
    );
    let rep_k = dfs.sensitivity(&mesh, &hspec, &mut ctx, &req_k).unwrap();
    let hk = 1e-4;
    let (mut hp, mut hm) = (hspec.clone(), hspec.clone());
    set_scalar_prop(&mut hp, "d1", "k", 2.0 + hk);
    set_scalar_prop(&mut hm, "d1", "k", 2.0 - hk);
    let jp = dfs.sensitivity(&mesh, &hp, &mut ctx, &req_k).unwrap().objective;
    let jm = dfs.sensitivity(&mesh, &hm, &mut ctx, &req_k).unwrap().objective;
    assert_rel_fd("dfs.heat.p3.MaterialScalar(k)", rep_k.gradients[0][0], (jp - jm) / (2.0 * hk), 1e-5);

    let r0 = vec![0.45];
    let mk_htopo = |d: Vec<f64>| DesignParam::TopologyDensity {
        domain: "d2".into(),
        filter_radius: 0.0,
        simp_penalty: 2.0,
        ramp_q: None,
        beta: 1.0,
        eta: 0.5,
        val_min: 1.0,
        val_max: 10.0,
        val_min_im: 0.0,
        val_max_im: 0.0,
        plasmon_damping: 0.0,
        property: None,
        initial_density: None,
        densities: d,
    };
    let rep_ht = dfs
        .sensitivity(&mesh, &hspec, &mut ctx, &SensitivityRequest::new(hobj.clone(), vec![mk_htopo(r0.clone())]))
        .unwrap();
    let ht = 1e-5;
    let jp = dfs
        .sensitivity(&mesh, &hspec, &mut ctx, &SensitivityRequest::new(hobj.clone(), vec![mk_htopo(vec![r0[0] + ht])]))
        .unwrap()
        .objective;
    let jm = dfs
        .sensitivity(&mesh, &hspec, &mut ctx, &SensitivityRequest::new(hobj, vec![mk_htopo(vec![r0[0] - ht])]))
        .unwrap()
        .objective;
    assert_rel_fd("dfs.heat.p3.TopologyDensity(k)", rep_ht.gradients[0][0], (jp - jm) / (2.0 * ht), 1e-5);

    // Conduction: Compliance (Joule power)
    let mut cspec = ProblemSpec::new("dfs", 3, "conduction");
    cspec.materials.insert("d1".into(), props_mat(&[("sigma", 100.0)]));
    cspec.materials.insert("d2".into(), props_mat(&[("sigma", 250.0)]));
    cspec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "voltage".into(), params: json!({ "value": 5.0 }) },
        BcSpec { on: "top".into(), kind: "ground".into(), params: json!({}) },
    ];
    let cobj = SensitivityObjective::Compliance { target: None };
    let req_sig = SensitivityRequest::new(
        cobj.clone(),
        vec![DesignParam::MaterialScalar { region: "d1".into(), property: "sigma".into(), min: None, max: None }],
    );
    let rep_sig = dfs.sensitivity(&mesh, &cspec, &mut ctx, &req_sig).unwrap();
    let hsig = 1e-3;
    let (mut cp, mut cm) = (cspec.clone(), cspec.clone());
    set_scalar_prop(&mut cp, "d1", "sigma", 100.0 + hsig);
    set_scalar_prop(&mut cm, "d1", "sigma", 100.0 - hsig);
    let jp = dfs.sensitivity(&mesh, &cp, &mut ctx, &req_sig).unwrap().objective;
    let jm = dfs.sensitivity(&mesh, &cm, &mut ctx, &req_sig).unwrap().objective;
    assert_rel_fd("dfs.conduction.p3.MaterialScalar(sigma)", rep_sig.gradients[0][0], (jp - jm) / (2.0 * hsig), 1e-5);

    let vel = stretch_vel(&mesh, 2, 1.0);
    let mut req_cs =
        SensitivityRequest::new(cobj, vec![DesignParam::ParamVar { name: "lz".into(), min: None, max: None }]);
    req_cs.shape_velocities.insert("lz".into(), vel.clone());
    let rep_cs = dfs.sensitivity(&mesh, &cspec, &mut ctx, &req_cs).unwrap();
    let hs = 1e-5;
    let mp = displace_mesh(&mesh, hs, &vel).unwrap();
    let mm = displace_mesh(&mesh, -hs, &vel).unwrap();
    let jp = dfs.sensitivity(&mp, &cspec, &mut ctx, &req_cs).unwrap().objective;
    let jm = dfs.sensitivity(&mm, &cspec, &mut ctx, &req_cs).unwrap().objective;
    assert_rel_fd("dfs.conduction.p3.ParamVar(lz)", rep_cs.gradients[0][0], (jp - jm) / (2.0 * hs), 1e-5);
}

#[test]
fn sms_elastic_static_and_eigen_hp_sensitivity_matches_fd() {
    let mesh = hex_box(1, 1, 2, 0.4, 0.25, 1.0, |_, _, k| if k == 0 { 1 } else { 2 });
    let resolver = TableResolver::new(&[("base", &[1]), ("tip", &[2])], &[("bot", &[5]), ("top", &[6])]);
    let sms = Sms;
    let mut ctx = make_ctx(&resolver);

    // Static elastic compliance
    let mut sspec = ProblemSpec::new("sms", 3, "static");
    sspec.materials.insert("base".into(), props_mat(&[("E", 100e9), ("nu", 0.30), ("rho", 2700.0)]));
    sspec.materials.insert("tip".into(), props_mat(&[("E", 70e9), ("nu", 0.33), ("rho", 2500.0)]));
    sspec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "fixed".into(), params: json!({}) },
        BcSpec { on: "top".into(), kind: "load".into(), params: json!({ "traction": [1e6, 0.0, -2e6] }) },
    ];
    let sobj = SensitivityObjective::Compliance { target: None };
    let req_e = SensitivityRequest::new(
        sobj.clone(),
        vec![DesignParam::MaterialScalar { region: "base".into(), property: "E".into(), min: None, max: None }],
    );
    let rep_e = sms.sensitivity(&mesh, &sspec, &mut ctx, &req_e).unwrap();
    let he = 1e6;
    let (mut sp, mut sm) = (sspec.clone(), sspec.clone());
    set_scalar_prop(&mut sp, "base", "E", 100e9 + he);
    set_scalar_prop(&mut sm, "base", "E", 100e9 - he);
    let jp = sms.sensitivity(&mesh, &sp, &mut ctx, &req_e).unwrap().objective;
    let jm = sms.sensitivity(&mesh, &sm, &mut ctx, &req_e).unwrap().objective;
    assert_rel_fd("sms.static.p3.MaterialScalar(E)", rep_e.gradients[0][0], (jp - jm) / (2.0 * he), 1e-5);

    let r0 = vec![0.6];
    let mk_etopo = |d: Vec<f64>| DesignParam::TopologyDensity {
        domain: "tip".into(),
        filter_radius: 0.0,
        simp_penalty: 3.0,
        ramp_q: None,
        beta: 1.0,
        eta: 0.5,
        val_min: 1e-2,
        val_max: 1.0,
        val_min_im: 0.0,
        val_max_im: 0.0,
        plasmon_damping: 0.0,
        property: None,
        initial_density: None,
        densities: d,
    };
    let rep_et = sms
        .sensitivity(&mesh, &sspec, &mut ctx, &SensitivityRequest::new(sobj.clone(), vec![mk_etopo(r0.clone())]))
        .unwrap();
    let ht = 1e-5;
    let jp = sms
        .sensitivity(&mesh, &sspec, &mut ctx, &SensitivityRequest::new(sobj.clone(), vec![mk_etopo(vec![r0[0] + ht])]))
        .unwrap()
        .objective;
    let jm = sms
        .sensitivity(&mesh, &sspec, &mut ctx, &SensitivityRequest::new(sobj.clone(), vec![mk_etopo(vec![r0[0] - ht])]))
        .unwrap()
        .objective;
    assert_rel_fd("sms.static.p3.TopologyDensity", rep_et.gradients[0][0], (jp - jm) / (2.0 * ht), 1e-5);

    let vel = stretch_vel(&mesh, 2, 1.0);
    let mut req_ss =
        SensitivityRequest::new(sobj, vec![DesignParam::ParamVar { name: "lz".into(), min: None, max: None }]);
    req_ss.shape_velocities.insert("lz".into(), vel.clone());
    let rep_ss = sms.sensitivity(&mesh, &sspec, &mut ctx, &req_ss).unwrap();
    let hs = 1e-5;
    let mp = displace_mesh(&mesh, hs, &vel).unwrap();
    let mm = displace_mesh(&mesh, -hs, &vel).unwrap();
    let jp = sms.sensitivity(&mp, &sspec, &mut ctx, &req_ss).unwrap().objective;
    let jm = sms.sensitivity(&mm, &sspec, &mut ctx, &req_ss).unwrap().objective;
    assert_rel_fd("sms.static.p3.ParamVar(lz)", rep_ss.gradients[0][0], (jp - jm) / (2.0 * hs), 1e-5);

    // Eigenfrequency elastic (unequal cross-section => strictly simple fundamental mode)
    let mut espec = ProblemSpec::new("sms", 3, "eigenfrequency");
    espec.study = StudySpec { kind: "eigenfrequency".into(), params: json!({ "n_modes": 3, "f_search": 0.0 }) };
    espec.materials.insert("base".into(), props_mat(&[("E", 100e9), ("nu", 0.30), ("rho", 2700.0)]));
    espec.materials.insert("tip".into(), props_mat(&[("E", 70e9), ("nu", 0.33), ("rho", 2500.0)]));
    espec.bcs = vec![BcSpec { on: "bot".into(), kind: "fixed".into(), params: json!({}) }];
    let eobj = SensitivityObjective::Eigenfrequency { mode: 0, target_hz: None, scale_hz: None };
    let req_ee = SensitivityRequest::new(
        eobj.clone(),
        vec![DesignParam::MaterialScalar { region: "base".into(), property: "E".into(), min: None, max: None }],
    );
    let rep_ee = sms.sensitivity(&mesh, &espec, &mut ctx, &req_ee).unwrap();
    let (mut ep, mut em) = (espec.clone(), espec.clone());
    set_scalar_prop(&mut ep, "base", "E", 100e9 + he);
    set_scalar_prop(&mut em, "base", "E", 100e9 - he);
    let jp = sms.sensitivity(&mesh, &ep, &mut ctx, &req_ee).unwrap().objective;
    let jm = sms.sensitivity(&mesh, &em, &mut ctx, &req_ee).unwrap().objective;
    assert_rel_fd("sms.eigen.p3.MaterialScalar(E)", rep_ee.gradients[0][0], (jp - jm) / (2.0 * he), 1e-5);

    let rep_et = sms
        .sensitivity(&mesh, &espec, &mut ctx, &SensitivityRequest::new(eobj.clone(), vec![mk_etopo(r0.clone())]))
        .unwrap();
    let jp = sms
        .sensitivity(&mesh, &espec, &mut ctx, &SensitivityRequest::new(eobj.clone(), vec![mk_etopo(vec![r0[0] + ht])]))
        .unwrap()
        .objective;
    let jm = sms
        .sensitivity(&mesh, &espec, &mut ctx, &SensitivityRequest::new(eobj, vec![mk_etopo(vec![r0[0] - ht])]))
        .unwrap()
        .objective;
    assert_rel_fd("sms.eigen.p3.TopologyDensity", rep_et.gradients[0][0], (jp - jm) / (2.0 * ht), 1e-5);
}

#[test]
fn sms_piezo_static_and_eigen_hp_sensitivity_matches_fd() {
    let (lx, ly, lz) = (1.0e-6, 1.5e-6, 2.0e-6);
    let mesh = hex_box(1, 1, 2, lx, ly, lz, |_, _, _| 1);
    let resolver = TableResolver::new(&[("aln", &[1])], &[("bot", &[5]), ("top", &[6])]);
    let sms = Sms;

    let mk_lib = |c33: f64, e33: f64| -> std::sync::Arc<femcore::material::Library> {
        let mut texts = BTreeMap::new();
        texts.insert(
            "gate_aln".to_string(),
            format!(
                "format = 2\nname = \"gate_aln\"\nkind = \"dielectric\"\npoint_group = \"6mm\"\ndensity = \"3260.0 kg/m^3\"\nsource = \"gate\"\n\
                 [elastic]\nclass = \"hexagonal\"\nunit = \"Pa\"\nc11 = 410e9\nc12 = 149e9\nc13 = 99e9\nc33 = {c33}\nc44 = 125e9\nsource = \"gate\"\n\
                 [dielectric]\neps_clamped = {{ perp = 9.0, par = 10.7 }}\nsource = \"gate\"\n\
                 [piezoelectric]\nform = \"stress_charge\"\nunit = \"C/m^2\"\ne31 = -0.58\ne33 = {e33}\ne15 = -0.48\nsource = \"gate\"\n"
            ),
        );
        std::sync::Arc::new(femcore::material::Library::default().with_texts(&texts).expect("valid AlN TOML"))
    };
    let mut ctx = make_ctx(&resolver);
    ctx.library = Some(mk_lib(389e9, 1.55));

    // Static piezo
    let mut pspec = ProblemSpec::new("sms", 3, "static");
    pspec.params = json!({ "piezoelectric": "on" });
    pspec.materials.insert("aln".into(), MaterialAssign::Named("gate_aln".into()));
    pspec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "fixed".into(), params: json!({}) },
        BcSpec { on: "bot".into(), kind: "ground".into(), params: json!({}) },
        BcSpec { on: "top".into(), kind: "potential".into(), params: json!({ "value": 5.0 }) },
        BcSpec { on: "top".into(), kind: "load".into(), params: json!({ "traction": [0.0, 0.0, 1e6] }) },
    ];
    let sobj = SensitivityObjective::Compliance { target: None };
    let req_e33 = SensitivityRequest::new(
        sobj.clone(),
        vec![DesignParam::MaterialScalar { region: "aln".into(), property: "e33".into(), min: None, max: None }],
    );
    let rep_e33 = sms.sensitivity(&mesh, &pspec, &mut ctx, &req_e33).unwrap();
    let he33 = 1e-3;
    let mut ctx_p = make_ctx(&resolver);
    ctx_p.library = Some(mk_lib(389e9, 1.55 + he33));
    let mut ctx_m = make_ctx(&resolver);
    ctx_m.library = Some(mk_lib(389e9, 1.55 - he33));
    let jp = sms.sensitivity(&mesh, &pspec, &mut ctx_p, &req_e33).unwrap().objective;
    let jm = sms.sensitivity(&mesh, &pspec, &mut ctx_m, &req_e33).unwrap().objective;
    assert_rel_fd("sms.piezo_static.p3.MaterialScalar(e33)", rep_e33.gradients[0][0], (jp - jm) / (2.0 * he33), 1e-5);

    let vel = stretch_vel(&mesh, 2, lz);
    let mut req_ps =
        SensitivityRequest::new(sobj, vec![DesignParam::ParamVar { name: "lz".into(), min: None, max: None }]);
    req_ps.shape_velocities.insert("lz".into(), vel.clone());
    let rep_ps = sms.sensitivity(&mesh, &pspec, &mut ctx, &req_ps).unwrap();
    let hs = 1e-5 * lz;
    let mp = displace_mesh(&mesh, hs, &vel).unwrap();
    let mm = displace_mesh(&mesh, -hs, &vel).unwrap();
    let jp = sms.sensitivity(&mp, &pspec, &mut ctx, &req_ps).unwrap().objective;
    let jm = sms.sensitivity(&mm, &pspec, &mut ctx, &req_ps).unwrap().objective;
    assert_rel_fd("sms.piezo_static.p3.ParamVar(lz)", rep_ps.gradients[0][0], (jp - jm) / (2.0 * hs), 1e-5);

    // Eigenfrequency piezo
    let mut espec = ProblemSpec::new("sms", 3, "eigenfrequency");
    espec.study = StudySpec { kind: "eigenfrequency".into(), params: json!({ "n_modes": 3, "f_search": 0.0 }) };
    espec.params = json!({ "piezoelectric": "on" });
    espec.materials.insert("aln".into(), MaterialAssign::Named("gate_aln".into()));
    espec.bcs = vec![
        BcSpec { on: "bot".into(), kind: "fixed".into(), params: json!({}) },
        BcSpec { on: "bot".into(), kind: "ground".into(), params: json!({}) },
        BcSpec { on: "top".into(), kind: "ground".into(), params: json!({}) },
    ];
    let eobj = SensitivityObjective::Eigenfrequency { mode: 0, target_hz: None, scale_hz: None };
    let req_pe = SensitivityRequest::new(
        eobj.clone(),
        vec![DesignParam::MaterialScalar { region: "aln".into(), property: "e33".into(), min: None, max: None }],
    );
    let rep_pe = sms.sensitivity(&mesh, &espec, &mut ctx, &req_pe).unwrap();
    let jp = sms.sensitivity(&mesh, &espec, &mut ctx_p, &req_pe).unwrap().objective;
    let jm = sms.sensitivity(&mesh, &espec, &mut ctx_m, &req_pe).unwrap().objective;
    assert_rel_fd("sms.piezo_eigen.p3.MaterialScalar(e33)", rep_pe.gradients[0][0], (jp - jm) / (2.0 * he33), 1e-5);

    let req_prho = SensitivityRequest::new(
        eobj.clone(),
        vec![DesignParam::MaterialScalar { region: "aln".into(), property: "rho".into(), min: None, max: None }],
    );
    let rep_prho = sms.sensitivity(&mesh, &espec, &mut ctx, &req_prho).unwrap();
    let hrho = 1.0;
    let mk_lib_rho = |rho: f64| -> std::sync::Arc<femcore::material::Library> {
        let mut texts = BTreeMap::new();
        texts.insert(
            "gate_aln".to_string(),
            format!(
                "format = 2\nname = \"gate_aln\"\nkind = \"dielectric\"\npoint_group = \"6mm\"\ndensity = \"{rho} kg/m^3\"\nsource = \"gate\"\n\
                 [elastic]\nclass = \"hexagonal\"\nunit = \"Pa\"\nc11 = 410e9\nc12 = 149e9\nc13 = 99e9\nc33 = 389e9\nc44 = 125e9\nsource = \"gate\"\n\
                 [dielectric]\neps_clamped = {{ perp = 9.0, par = 10.7 }}\nsource = \"gate\"\n\
                 [piezoelectric]\nform = \"stress_charge\"\nunit = \"C/m^2\"\ne31 = -0.58\ne33 = 1.55\ne15 = -0.48\nsource = \"gate\"\n"
            ),
        );
        std::sync::Arc::new(femcore::material::Library::default().with_texts(&texts).expect("valid AlN TOML"))
    };
    let mut ctx_rp = make_ctx(&resolver);
    ctx_rp.library = Some(mk_lib_rho(3260.0 + hrho));
    let mut ctx_rm = make_ctx(&resolver);
    ctx_rm.library = Some(mk_lib_rho(3260.0 - hrho));
    let jp = sms.sensitivity(&mesh, &espec, &mut ctx_rp, &req_prho).unwrap().objective;
    let jm = sms.sensitivity(&mesh, &espec, &mut ctx_rm, &req_prho).unwrap().objective;
    assert_rel_fd("sms.piezo_eigen.p3.MaterialScalar(rho)", rep_prho.gradients[0][0], (jp - jm) / (2.0 * hrho), 1e-5);

    let mut req_pes =
        SensitivityRequest::new(eobj.clone(), vec![DesignParam::ParamVar { name: "lz".into(), min: None, max: None }]);
    req_pes.shape_velocities.insert("lz".into(), vel.clone());
    let rep_pes = sms.sensitivity(&mesh, &espec, &mut ctx, &req_pes).unwrap();
    let jp = sms.sensitivity(&mp, &espec, &mut ctx, &req_pes).unwrap().objective;
    let jm = sms.sensitivity(&mm, &espec, &mut ctx, &req_pes).unwrap().objective;
    assert_rel_fd("sms.piezo_eigen.p3.ParamVar(lz)", rep_pes.gradients[0][0], (jp - jm) / (2.0 * hs), 1e-5);

    // Negative guard: TopologyDensity on piezo order=3 returns Error::Unsupported
    let req_pt = SensitivityRequest::new(
        eobj,
        vec![DesignParam::TopologyDensity {
            domain: "aln".into(),
            filter_radius: 0.0,
            simp_penalty: 3.0,
            ramp_q: None,
            beta: 1.0,
            eta: 0.5,
            val_min: 1e-2,
            val_max: 1.0,
            val_min_im: 0.0,
            val_max_im: 0.0,
            plasmon_damping: 0.0,
            property: None,
            initial_density: None,
            densities: vec![0.5, 0.5],
        }],
    );
    assert!(matches!(sms.sensitivity(&mesh, &espec, &mut ctx, &req_pt), Err(Error::Unsupported(_))));
}

#[test]
fn ems_cavity_bloch_and_driven_hp_sensitivity_matches_fd() {
    let ems = Ems;

    // 1. Cavity (unequal sides => simple TE101 mode, partially dielectric filled)
    let cmesh = hex_box(2, 1, 1, 0.023, 0.017, 0.011, |i, _, _| if i == 0 { 1 } else { 2 });
    let cres = TableResolver::new(&[("diel", &[1]), ("air", &[2])], &[]);
    let mut cctx = make_ctx(&cres);
    let mut cspec = ProblemSpec::new("ems", 3, "cavity");
    cspec.study = StudySpec { kind: "cavity".into(), params: json!({ "n_modes": 2, "f_search": 8.0e9 }) };
    cspec.materials.insert("diel".into(), props_mat(&[("eps_r", 2.5)]));
    cspec.materials.insert("air".into(), props_mat(&[("eps_r", 1.0)]));
    let cobj = SensitivityObjective::Eigenfrequency { mode: 0, target_hz: None, scale_hz: None };

    let req_cm = SensitivityRequest::new(
        cobj.clone(),
        vec![DesignParam::MaterialScalar { region: "diel".into(), property: "eps_r".into(), min: None, max: None }],
    );
    let rep_cm = ems.sensitivity(&cmesh, &cspec, &mut cctx, &req_cm).unwrap();
    let heps = 1e-4;
    let (mut cp, mut cm) = (cspec.clone(), cspec.clone());
    set_scalar_prop(&mut cp, "diel", "eps_r", 2.5 + heps);
    set_scalar_prop(&mut cm, "diel", "eps_r", 2.5 - heps);
    let jp = ems.sensitivity(&cmesh, &cp, &mut cctx, &req_cm).unwrap().objective;
    let jm = ems.sensitivity(&cmesh, &cm, &mut cctx, &req_cm).unwrap().objective;
    assert_rel_fd("ems.cavity.p3.MaterialScalar(eps_r)", rep_cm.gradients[0][0], (jp - jm) / (2.0 * heps), 1e-5);

    let r0 = vec![0.4];
    let mk_ctopo = |d: Vec<f64>| DesignParam::TopologyDensity {
        domain: "diel".into(),
        filter_radius: 0.0,
        simp_penalty: 2.0,
        ramp_q: None,
        beta: 1.0,
        eta: 0.5,
        val_min: 1.0,
        val_max: 4.0,
        val_min_im: 0.0,
        val_max_im: 0.0,
        plasmon_damping: 0.0,
        property: None,
        initial_density: None,
        densities: d,
    };
    let rep_ct = ems
        .sensitivity(&cmesh, &cspec, &mut cctx, &SensitivityRequest::new(cobj.clone(), vec![mk_ctopo(r0.clone())]))
        .unwrap();
    let ht = 1e-5;
    let jp = ems
        .sensitivity(
            &cmesh,
            &cspec,
            &mut cctx,
            &SensitivityRequest::new(cobj.clone(), vec![mk_ctopo(vec![r0[0] + ht])]),
        )
        .unwrap()
        .objective;
    let jm = ems
        .sensitivity(
            &cmesh,
            &cspec,
            &mut cctx,
            &SensitivityRequest::new(cobj.clone(), vec![mk_ctopo(vec![r0[0] - ht])]),
        )
        .unwrap()
        .objective;
    assert_rel_fd("ems.cavity.p3.TopologyDensity", rep_ct.gradients[0][0], (jp - jm) / (2.0 * ht), 1e-5);

    let vel_x = stretch_vel(&cmesh, 0, 0.023);
    let mut req_cs =
        SensitivityRequest::new(cobj, vec![DesignParam::ParamVar { name: "lx".into(), min: None, max: None }]);
    req_cs.shape_velocities.insert("lx".into(), vel_x.clone());
    let rep_cs = ems.sensitivity(&cmesh, &cspec, &mut cctx, &req_cs).unwrap();
    let hs = 1e-5 * 0.023;
    let mp = displace_mesh(&cmesh, hs, &vel_x).unwrap();
    let mm = displace_mesh(&cmesh, -hs, &vel_x).unwrap();
    let jp = ems.sensitivity(&mp, &cspec, &mut cctx, &req_cs).unwrap().objective;
    let jm = ems.sensitivity(&mm, &cspec, &mut cctx, &req_cs).unwrap().objective;
    assert_rel_fd("ems.cavity.p3.ParamVar(lx)", rep_cs.gradients[0][0], (jp - jm) / (2.0 * hs), 1e-5);

    // 2. Bloch (dielectric-loaded WR-90 cell periodic along y)
    let bmesh = hex_box(2, 1, 1, 0.02286, 0.010, 0.01016, |i, _, _| if i == 0 { 1 } else { 2 });
    let bres = TableResolver::new(&[("diel", &[1]), ("air", &[2])], &[("ymin", &[3]), ("ymax", &[4])]);
    let mut bctx = make_ctx(&bres);
    let mut bspec = ProblemSpec::new("ems", 3, "bloch");
    bspec.study = StudySpec {
        kind: "bloch".into(),
        params: json!({ "freq": 10.0e9, "n_target": 1.0, "n_modes": 1, "brillouin_zone": 1 }),
    };
    bspec.materials.insert("diel".into(), props_mat(&[("eps_r", 2.25)]));
    bspec.materials.insert("air".into(), props_mat(&[("eps_r", 1.0)]));
    bspec.bcs =
        vec![BcSpec { on: "ymin".into(), kind: "periodic".into(), params: json!({ "dest": "ymax", "phase": 0.0 }) }];
    let bobj = SensitivityObjective::EffectiveIndex { mode: 0, target_neff: None };
    let req_bm = SensitivityRequest::new(
        bobj,
        vec![DesignParam::MaterialScalar { region: "diel".into(), property: "eps_r".into(), min: None, max: None }],
    );
    let rep_bm = ems.sensitivity(&bmesh, &bspec, &mut bctx, &req_bm).unwrap();
    let (mut bp, mut bm) = (bspec.clone(), bspec.clone());
    set_scalar_prop(&mut bp, "diel", "eps_r", 2.25 + heps);
    set_scalar_prop(&mut bm, "diel", "eps_r", 2.25 - heps);
    let jp = ems.sensitivity(&bmesh, &bp, &mut bctx, &req_bm).unwrap().objective;
    let jm = ems.sensitivity(&bmesh, &bm, &mut bctx, &req_bm).unwrap().objective;
    assert_rel_fd("ems.bloch.p3.MaterialScalar(eps_r)", rep_bm.gradients[0][0], (jp - jm) / (2.0 * heps), 1e-5);

    // 3. Driven (WR-90 waveguide with dielectric slab in the middle => non-trivial d|S21|^2/deps_r)
    let dmesh = hex_box(1, 3, 1, 0.02286, 0.030, 0.01016, |_, j, _| if j == 1 { 2 } else { 1 });
    let dres = TableResolver::new(&[("air", &[1]), ("slab", &[2])], &[("p1", &[3]), ("p2", &[4])]);
    let mut dctx = make_ctx(&dres);
    let mut dspec = ProblemSpec::new("ems", 3, "driven");
    dspec.study = StudySpec {
        kind: "driven".into(),
        params: json!({ "f_min": 10.0e9, "f_max": 10.0e9, "n_points": 1, "solver": "direct", "sweep_mode": "uniform" }),
    };
    dspec.materials.insert("air".into(), props_mat(&[("eps_r", 1.0)]));
    dspec.materials.insert("slab".into(), props_mat(&[("eps_r", 3.0)]));
    dspec.bcs = vec![
        BcSpec { on: "p1".into(), kind: "waveport".into(), params: json!({ "name": "P1", "mode": 1 }) },
        BcSpec { on: "p2".into(), kind: "waveport".into(), params: json!({ "name": "P2", "mode": 1 }) },
    ];
    let dobj = SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: Some(0), target: None };
    let req_dm = SensitivityRequest::new(
        dobj.clone(),
        vec![DesignParam::MaterialScalar { region: "slab".into(), property: "eps_r".into(), min: None, max: None }],
    );
    let rep_dm = ems.sensitivity(&dmesh, &dspec, &mut dctx, &req_dm).unwrap();
    let (mut dp, mut dm) = (dspec.clone(), dspec.clone());
    set_scalar_prop(&mut dp, "slab", "eps_r", 3.0 + heps);
    set_scalar_prop(&mut dm, "slab", "eps_r", 3.0 - heps);
    let jp = ems.sensitivity(&dmesh, &dp, &mut dctx, &req_dm).unwrap().objective;
    let jm = ems.sensitivity(&dmesh, &dm, &mut dctx, &req_dm).unwrap().objective;
    assert_rel_fd("ems.driven.p3.MaterialScalar(eps_r)", rep_dm.gradients[0][0], (jp - jm) / (2.0 * heps), 1e-5);

    let mk_dtopo = |d: Vec<f64>| DesignParam::TopologyDensity {
        domain: "slab".into(),
        filter_radius: 0.0,
        simp_penalty: 2.0,
        ramp_q: None,
        beta: 1.0,
        eta: 0.5,
        val_min: 1.0,
        val_max: 5.0,
        val_min_im: 0.0,
        val_max_im: 0.0,
        plasmon_damping: 0.0,
        property: None,
        initial_density: None,
        densities: d,
    };
    let rep_dt = ems
        .sensitivity(&dmesh, &dspec, &mut dctx, &SensitivityRequest::new(dobj.clone(), vec![mk_dtopo(vec![0.55])]))
        .unwrap();
    let jp = ems
        .sensitivity(&dmesh, &dspec, &mut dctx, &SensitivityRequest::new(dobj.clone(), vec![mk_dtopo(vec![0.55 + ht])]))
        .unwrap()
        .objective;
    let jm = ems
        .sensitivity(&dmesh, &dspec, &mut dctx, &SensitivityRequest::new(dobj, vec![mk_dtopo(vec![0.55 - ht])]))
        .unwrap()
        .objective;
    assert_rel_fd("ems.driven.p3.TopologyDensity", rep_dt.gradients[0][0], (jp - jm) / (2.0 * ht), 1e-5);
}

#[test]
fn unsupported_hp_sensitivity_requests_return_error_unsupported() {
    let mesh3 = hex_box(1, 1, 1, 1.0, 1.0, 1.0, |_, _, _| 1);
    let res3 = TableResolver::new(&[("d1", &[1])], &[("bot", &[5]), ("top", &[6])]);
    let mut ctx3 = make_ctx(&res3);

    // 1. sms driven order=3
    let mut sms_drv = ProblemSpec::new("sms", 3, "driven");
    sms_drv.materials.insert("d1".into(), props_mat(&[("E", 100e9), ("nu", 0.3), ("rho", 2700.0)]));
    let req_s = SensitivityRequest::new(
        SensitivityObjective::Transmission { out_port: 0, in_port: 0, freq_index: Some(0), target: None },
        vec![DesignParam::MaterialScalar { region: "d1".into(), property: "E".into(), min: None, max: None }],
    );
    assert!(matches!(Sms.sensitivity(&mesh3, &sms_drv, &mut ctx3, &req_s), Err(Error::Unsupported(_))));

    // 2. ems modes order=3 (on 2D mesh)
    let mut cm2 = CellMesh::<2>::new();
    cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
    let mesh2 = Mesh::D2(cm2);
    let res2 = TableResolver::new(&[("d1", &[1])], &[]);
    let mut ctx2 = make_ctx(&res2);
    let mut ems_modes = ProblemSpec::new("ems", 3, "modes");
    ems_modes.study =
        StudySpec { kind: "modes".into(), params: json!({ "freq": 10e9, "n_target": 1.0, "n_modes": 1 }) };
    ems_modes.materials.insert("d1".into(), props_mat(&[("eps_r", 2.0)]));
    let req_e = SensitivityRequest::new(
        SensitivityObjective::EffectiveIndex { mode: 0, target_neff: None },
        vec![DesignParam::MaterialScalar { region: "d1".into(), property: "eps_r".into(), min: None, max: None }],
    );
    assert!(matches!(Ems.sensitivity(&mesh2, &ems_modes, &mut ctx2, &req_e), Err(Error::Unsupported(_))));

    // 3. dfs 2D order=3
    let mut dfs2 = ProblemSpec::new("dfs", 3, "electrostatic");
    dfs2.materials.insert("d1".into(), props_mat(&[("eps_r", 2.0)]));
    let req_d = SensitivityRequest::new(
        SensitivityObjective::Compliance { target: None },
        vec![DesignParam::MaterialScalar { region: "d1".into(), property: "eps_r".into(), min: None, max: None }],
    );
    assert!(matches!(Dfs.sensitivity(&mesh2, &dfs2, &mut ctx2, &req_d), Err(Error::Unsupported(_))));
}
