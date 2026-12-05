// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Finite-difference vs discrete adjoint sensitivity verification for `nyx-dfs`
//! `Study::Conduction` (`Compliance` Joule power across `MaterialScalar`, `ParamVar`,
//! `TopologyDensity`, mixed voltage/current BCs, target tracking, and `0-ULP` threads).

use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts, MeshedGeom};
use femcore::topology::{compute_shape_velocity, displace_mesh};
use geom::model::Model;
use nyx_dfs::Dfs;
use nyx_physics::{
    BcSpec, Ctx, DesignParam, Error, LabelResolver, MaterialAssign, Physics, ProblemSpec, SensitivityObjective,
    SensitivityRequest,
};
use serde_json::json;
use std::collections::BTreeMap;
use std::process::Command;

struct TestResolver<'a>(&'a MeshedGeom);

impl LabelResolver for TestResolver<'_> {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        let v = self.0.domains(region);
        if v.is_empty() {
            Err(Error::invalid(format!("unknown domain '{region}'")))
        } else {
            Ok(v)
        }
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        let b = self.0.boundary(selector);
        if !b.is_empty() {
            return Ok(b);
        }
        self.0.select(selector).map_err(Error::invalid)
    }
}

fn props(pairs: &[(&str, f64)]) -> MaterialAssign {
    let mut m = BTreeMap::new();
    for &(k, v) in pairs {
        m.insert(k.to_string(), v);
    }
    MaterialAssign::Props(m)
}

fn run_conduction_case(with_current_load: bool) {
    let mut m = Model::new_2d();
    m.param("L", 0.02);
    let strip = m.rect("cond", (0.0, 0.0), ("L", 0.006));
    m.overlay(&[("cond", strip)]);

    let ev0 = evaluate(&m.list).unwrap();
    let meshed = mesh_geom_2d(ev0, &GeomMeshOpts::new(0.002)).unwrap();
    let mesh = meshed.into_exchange_mesh().unwrap();
    let vel_l = compute_shape_velocity(&m.list, &meshed.eval, &mesh, "L", None).unwrap();
    let resolver = TestResolver(&meshed);

    let sig0 = 3.5e7;
    let make_spec = |sig: f64| -> ProblemSpec {
        let mut spec = ProblemSpec::new("dfs", 2, "conduction");
        spec.materials.insert("cond".into(), props(&[("sigma", sig)]));
        spec.bcs.push(BcSpec { on: "plane(x = 0)".into(), kind: "ground".into(), params: json!({}) });
        if with_current_load {
            spec.bcs.push(BcSpec {
                on: "plane(x = 0.02)".into(),
                kind: "current_density".into(),
                params: json!({ "value": 1.0e5 }),
            });
        } else {
            spec.bcs.push(BcSpec {
                on: "plane(x = 0.02)".into(),
                kind: "voltage".into(),
                params: json!({ "value": 0.05 }),
            });
        }
        spec
    };

    let spec0 = make_spec(sig0);
    let mut ctx = Ctx::new(&resolver);

    let req = |target: Option<f64>| {
        let mut r = SensitivityRequest::new(
            SensitivityObjective::Compliance { target },
            vec![
                DesignParam::ParamVar { name: "L".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "cond".into(), property: "sigma".into(), min: None, max: None },
            ],
        );
        r.shape_velocities.insert("L".into(), vel_l.clone());
        r
    };

    let target = if with_current_load { Some(0.015) } else { None };
    let rep = Dfs.sensitivity(&mesh, &spec0, &mut ctx, &req(target)).unwrap();

    let eval_obj = |m_cur: &nyx_physics::Mesh, sp: &ProblemSpec, c_ref: &mut Ctx| {
        let rq = SensitivityRequest::new(
            SensitivityObjective::Compliance { target },
            vec![DesignParam::MaterialScalar { region: "cond".into(), property: "sigma".into(), min: None, max: None }],
        );
        Dfs.sensitivity(m_cur, sp, c_ref, &rq).unwrap().objective
    };

    // 1. ParamVar (`L`)
    let hl = 1e-7;
    let mp = displace_mesh(&mesh, hl, &vel_l).unwrap();
    let mm = displace_mesh(&mesh, -hl, &vel_l).unwrap();
    let fd_l = (eval_obj(&mp, &spec0, &mut ctx) - eval_obj(&mm, &spec0, &mut ctx)) / (2.0 * hl);
    let adj_l = rep.gradients[0][0];
    let rel_l = (adj_l - fd_l).abs() / fd_l.abs();
    assert!(rel_l < 1e-6, "conduction dJ/dL (load={with_current_load}) adj={adj_l:e} vs FD={fd_l:e} rel={rel_l:e}");

    // 2. MaterialScalar (`cond.sigma`)
    let hs = 1e-5 * sig0;
    let fd_s = (eval_obj(&mesh, &make_spec(sig0 + hs), &mut ctx) - eval_obj(&mesh, &make_spec(sig0 - hs), &mut ctx))
        / (2.0 * hs);
    let adj_s = rep.gradients[1][0];
    let rel_s = (adj_s - fd_s).abs() / fd_s.abs();
    assert!(rel_s < 1e-6, "conduction dJ/dsigma (load={with_current_load}) adj={adj_s:e} vs FD={fd_s:e} rel={rel_s:e}");

    // 3. TopologyDensity on `cond` (`sigma` SIMP)
    let simplex = mesh.discretise().unwrap();
    let nc = simplex.n_cells();
    let rho0: Vec<f64> = (0..nc).map(|i| 0.45 + 0.35 * ((i as f64 + 1.0) * 0.71).sin()).collect();
    let dir: Vec<f64> = (0..nc).map(|i| 0.3 + 0.5 * ((i as f64 + 2.0) * 0.59).cos().abs()).collect();
    let eval_topo = |rv: Vec<f64>, c_ref: &mut Ctx| {
        let rq = SensitivityRequest::new(
            SensitivityObjective::Compliance { target },
            vec![DesignParam::TopologyDensity {
                domain: "cond".into(),
                property: Some("sigma".into()),
                filter_radius: 0.0025,
                beta: 4.0,
                eta: 0.5,
                simp_penalty: 3.0,
                ramp_q: None,
                val_min: 1.0e6,
                val_max: 5.0e7,
                val_min_im: 0.0,
                val_max_im: 0.0,
                plasmon_damping: 0.0,
                initial_density: None,
                densities: rv,
            }],
        );
        Dfs.sensitivity(&mesh, &spec0, c_ref, &rq).unwrap()
    };
    let rep_t = eval_topo(rho0.clone(), &mut ctx);
    let hr = 1e-6;
    let rp: Vec<f64> = rho0.iter().zip(&dir).map(|(r, d)| r + hr * d).collect();
    let rm: Vec<f64> = rho0.iter().zip(&dir).map(|(r, d)| r - hr * d).collect();
    let fd_t = (eval_topo(rp, &mut ctx).objective - eval_topo(rm, &mut ctx).objective) / (2.0 * hr);
    let adj_t: f64 = rep_t.gradients[0].iter().zip(&dir).map(|(g, d)| g * d).sum();
    let rel_t = (adj_t - fd_t).abs() / fd_t.abs();
    assert!(rel_t < 1e-6, "conduction topology (load={with_current_load}) adj={adj_t:e} vs FD={fd_t:e} rel={rel_t:e}");
}

#[test]
fn conduction_joule_power_adjoints_match_fd_and_are_thread_deterministic() {
    if let Ok(nt) = std::env::var("NYX_CONDUCTION_ADJ_THREADS") {
        let mut m = Model::new_2d();
        let strip = m.rect("cond", (0.0, 0.0), (0.02, 0.006));
        m.overlay(&[("cond", strip)]);
        let ev0 = evaluate(&m.list).unwrap();
        let meshed = mesh_geom_2d(ev0, &GeomMeshOpts::new(0.002)).unwrap();
        let mesh = meshed.into_exchange_mesh().unwrap();
        let resolver = TestResolver(&meshed);
        let mut spec = ProblemSpec::new("dfs", 2, "conduction");
        spec.materials.insert("cond".into(), props(&[("sigma", 3.5e7)]));
        spec.bcs.push(BcSpec { on: "plane(x = 0)".into(), kind: "ground".into(), params: json!({}) });
        spec.bcs.push(BcSpec {
            on: "plane(x = 0.02)".into(),
            kind: "voltage".into(),
            params: json!({ "value": 0.05 }),
        });
        let nc = mesh.discretise().unwrap().n_cells();
        let rho0: Vec<f64> = (0..nc).map(|i| 0.5 + 0.3 * ((i as f64 + 1.0) * 0.71).sin()).collect();
        let rq = SensitivityRequest::new(
            SensitivityObjective::Compliance { target: None },
            vec![DesignParam::TopologyDensity {
                domain: "cond".into(),
                property: Some("sigma".into()),
                filter_radius: 0.0025,
                beta: 4.0,
                eta: 0.5,
                simp_penalty: 3.0,
                ramp_q: None,
                val_min: 1.0e6,
                val_max: 5.0e7,
                val_min_im: 0.0,
                val_max_im: 0.0,
                plasmon_damping: 0.0,
                initial_density: None,
                densities: rho0,
            }],
        );
        let mut ctx = Ctx::new(&resolver);
        let rep = Dfs.sensitivity(&mesh, &spec, &mut ctx, &rq).unwrap();
        print!("DETERM_{nt}_OBJ:{:016x}:", rep.objective.to_bits());
        for g in &rep.flat_gradient {
            print!("{:016x},", g.to_bits());
        }
        println!();
        return;
    }

    run_conduction_case(false);
    run_conduction_case(true);

    // 0-ULP determinism check across threads 1 vs 8
    let exe = std::env::current_exe().unwrap();
    let run_threads = |t: &str| {
        let out = Command::new(&exe)
            .args([
                "--exact",
                "conduction_adjoint::conduction_joule_power_adjoints_match_fd_and_are_thread_deterministic",
                "--nocapture",
            ])
            .env("NYX_THREADS", t)
            .env("NYX_CONDUCTION_ADJ_THREADS", t)
            .output()
            .unwrap();
        assert!(out.status.success());
        let stdout = String::from_utf8_lossy(&out.stdout);
        stdout
            .lines()
            .find(|l| l.starts_with(&format!("DETERM_{t}_OBJ:")))
            .expect("missing determinism marker")
            .split_once(':')
            .unwrap()
            .1
            .to_string()
    };
    assert_eq!(run_threads("1"), run_threads("8"), "conduction adjoint must be 0-ULP across NYX_THREADS=1 vs 8");
}
