// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts, MeshedGeom};
use femcore::meshing::geomdrive3::mesh_geom_3d;
use femcore::testkit::block;
use femcore::topology::{compute_shape_velocity, displace_mesh};
use geom::model::Model;
use nyx_ems::ibc::{EPS0, MU0};
use nyx_ems::{Ems, C0};
use nyx_physics::{
    BcSpec, Ctx, DesignParam, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, SensitivityObjective,
    SensitivityRequest,
};
use serde_json::json;
use std::f64::consts::PI;
use std::process::Command;

struct GeomResolver<'a>(&'a MeshedGeom);

impl LabelResolver for GeomResolver<'_> {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        let ds = self.0.domains(region);
        if ds.is_empty() {
            Err(Error::invalid(format!("unknown domain '{region}'")))
        } else {
            Ok(ds)
        }
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        self.0.select(selector).map_err(Error::invalid)
    }
}

struct BlockResolver;

impl LabelResolver for BlockResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        match region {
            "core" | "guide" | "cav" => Ok(vec![1]),
            _ => Err(Error::invalid(format!("unknown block region '{region}'"))),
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
            "pmc_x" => Ok(vec![1, 6]),
            other => Err(Error::invalid(format!("unknown block boundary '{other}'"))),
        }
    }
}

fn chi3_3d_setup() -> (MeshedGeom, Mesh, femcore::topology::ShapeVelocityField) {
    let mut m3 = Model::new_3d();
    m3.param("W", 0.30e-6);
    let r = m3.rect("r", (0.0, 0.0), ("W", 0.22e-6));
    let bx = m3.extrude("bx", r, 0.0, 0.80e-6);
    m3.overlay(&[("core", bx)]);

    let ev = evaluate(&m3.list).unwrap();
    let meshed = mesh_geom_3d(ev, &GeomMeshOpts::new(0.16e-6)).unwrap();
    let mesh = meshed.into_exchange_mesh().unwrap();
    let vel_w = compute_shape_velocity(&m3.list, &meshed.eval, &mesh, "W", None).unwrap();
    (meshed, mesh, vel_w)
}

fn chi3_3d_spec(eps_r: f64, n2: f64, power_w: f64) -> ProblemSpec {
    let freq1 = C0 / 1.55e-6;
    let mut spec = ProblemSpec::new("ems", 1, "nonlinear_driven");
    spec.study.params = json!({
        "process": "chi3",
        "freq": freq1,
        "power_w": power_w,
        "drive_port": 0,
        "nl_solver": "newton",
        "rtol": 1e-12
    });
    spec.materials.insert("core".into(), MaterialAssign::Props([("eps_r".into(), eps_r), ("n_2".into(), n2)].into()));
    spec.bcs.push(BcSpec { on: "plane(x = 0)".into(), kind: "pmc".into(), params: json!({}) });
    spec.bcs.push(BcSpec {
        on: "plane(y = 0)".into(),
        kind: "lumped_port".into(),
        params: json!({"name": "in", "Z_0": 188.0, "direction": [0.0, 0.0, 1.0]}),
    });
    spec.bcs.push(BcSpec {
        on: "plane(y = 0.0000008)".into(),
        kind: "lumped_port".into(),
        params: json!({"name": "out", "Z_0": 188.0, "direction": [0.0, 0.0, 1.0]}),
    });
    spec
}

#[test]
fn chi3_driven_transmission_field_power_and_shape_adjoints_match_fd_below_1e_6() {
    let (meshed, mesh, vel_w) = chi3_3d_setup();
    let resolver = GeomResolver(&meshed);
    let mut ctx = Ctx::new(&resolver);

    let eps0 = 4.0;
    let n2_0 = 1.5e-15; // ~1% Kerr shift at P=0.5W, smooth single-branch Newton convergence
    let power_w = 0.5;
    let spec0 = chi3_3d_spec(eps0, n2_0, power_w);

    for (obj_label, obj) in [
        (
            "Transmission",
            SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: Some(0), target: Some(0.5) },
        ),
        ("FieldPower", SensitivityObjective::FieldPower { domain: "core".into(), in_port: 0, freq_index: Some(0) }),
    ] {
        let mut req = SensitivityRequest::new(
            obj.clone(),
            vec![
                DesignParam::ParamVar { name: "W".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "core".into(), property: "n_2".into(), min: None, max: None },
            ],
        );
        req.shape_velocities.insert("W".into(), vel_w.clone());
        let rep = Ems.sensitivity(&mesh, &spec0, &mut ctx, &req).unwrap();

        let eval_obj = |mc: &Mesh, sp: &ProblemSpec, cr: &mut Ctx| {
            let rq = SensitivityRequest::new(
                obj.clone(),
                vec![DesignParam::MaterialScalar {
                    region: "core".into(),
                    property: "eps_r".into(),
                    min: None,
                    max: None,
                }],
            );
            Ems.sensitivity(mc, sp, cr, &rq).unwrap().objective
        };

        let hw = 1e-11;
        let fd_w = (eval_obj(&displace_mesh(&mesh, hw, &vel_w).unwrap(), &spec0, &mut ctx)
            - eval_obj(&displace_mesh(&mesh, -hw, &vel_w).unwrap(), &spec0, &mut ctx))
            / (2.0 * hw);
        let rel_w = (rep.gradients[0][0] - fd_w).abs() / fd_w.abs().max(1e-30);
        assert!(rel_w < 1e-6, "chi3 {obj_label} dJ/dW adj={:e} vs FD={fd_w:e} rel={rel_w:e}", rep.gradients[0][0]);

        let heps = 1e-4;
        let fd_eps = (eval_obj(&mesh, &chi3_3d_spec(eps0 + heps, n2_0, power_w), &mut ctx)
            - eval_obj(&mesh, &chi3_3d_spec(eps0 - heps, n2_0, power_w), &mut ctx))
            / (2.0 * heps);
        let rel_eps = (rep.gradients[1][0] - fd_eps).abs() / fd_eps.abs().max(1e-30);
        assert!(
            rel_eps < 1e-6,
            "chi3 {obj_label} dJ/deps_r adj={:e} vs FD={fd_eps:e} rel={rel_eps:e}",
            rep.gradients[1][0]
        );

        let hn2 = 1e-4 * n2_0;
        let fd_n2 = (eval_obj(&mesh, &chi3_3d_spec(eps0, n2_0 + hn2, power_w), &mut ctx)
            - eval_obj(&mesh, &chi3_3d_spec(eps0, n2_0 - hn2, power_w), &mut ctx))
            / (2.0 * hn2);
        let rel_n2 = (rep.gradients[2][0] - fd_n2).abs() / fd_n2.abs().max(1e-30);
        assert!(rel_n2 < 1e-6, "chi3 {obj_label} dJ/dn_2 adj={:e} vs FD={fd_n2:e} rel={rel_n2:e}", rep.gradients[2][0]);
    }
}

#[test]
fn shg_depleted_transmission_and_pump_adjoints_match_fd_below_1e_6() {
    let lambda1 = 1.55e-6;
    let freq1 = C0 / lambda1;
    let omega1 = 2.0 * PI * freq1;
    let n0 = 2.0_f64;
    let eps0 = n0 * n0;
    let d33_0 = 25.0e-12_f64;
    let w_x = 0.15e-6;
    let h_z = 0.15e-6;
    let length = 2.0 * (lambda1 / n0);
    let gl = 0.70_f64;
    let gamma = gl / length;
    let power_w =
        (gamma * gamma) * (n0.powi(3) * EPS0 * C0.powi(3) * (w_x * h_z)) / (2.0 * omega1 * omega1 * d33_0 * d33_0);
    let z0_tem = (MU0 / EPS0).sqrt() / n0;

    let solver_mesh = block(w_x, length, h_z, 1, 24, 1);
    let mesh = Mesh::from_solver_mesh(&solver_mesh).unwrap();
    let mut ctx = Ctx::new(&BlockResolver);

    let make_shg = |eps_r: f64, d33: f64| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 2, "nonlinear_driven");
        s.study.params = json!({
            "process": "shg",
            "freq": freq1,
            "power_w": power_w,
            "drive_port": 0,
            "coupling": "depleted",
            "nl_solver": "newton",
            "rtol": 1e-12
        });
        s.materials.insert("core".into(), MaterialAssign::Props([("eps_r".into(), eps_r), ("d33".into(), d33)].into()));
        s.bcs.push(BcSpec { on: "pmc_x".into(), kind: "pmc".into(), params: json!({}) });
        s.bcs.push(BcSpec {
            on: "y0".into(),
            kind: "lumped_port".into(),
            params: json!({"name": "in", "Z_0": z0_tem, "direction": [0.0, 0.0, 1.0]}),
        });
        s.bcs.push(BcSpec {
            on: "y1".into(),
            kind: "lumped_port".into(),
            params: json!({"name": "out", "Z_0": z0_tem, "direction": [0.0, 0.0, 1.0]}),
        });
        s
    };

    let spec0 = make_shg(eps0, d33_0);
    for (label, freq_idx, target) in [("shg_2omega", 1usize, None), ("pump_omega", 0usize, Some(0.4))] {
        let obj = SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: Some(freq_idx), target };
        let req = SensitivityRequest::new(
            obj.clone(),
            vec![
                DesignParam::MaterialScalar { region: "core".into(), property: "d33".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None },
            ],
        );
        let rep = Ems.sensitivity(&mesh, &spec0, &mut ctx, &req).unwrap();

        let eval_obj = |sp: &ProblemSpec, cr: &mut Ctx| {
            let rq = SensitivityRequest::new(
                obj.clone(),
                vec![DesignParam::MaterialScalar {
                    region: "core".into(),
                    property: "d33".into(),
                    min: None,
                    max: None,
                }],
            );
            Ems.sensitivity(&mesh, sp, cr, &rq).unwrap().objective
        };

        let hd = 1e-4 * d33_0;
        let fd_d = (eval_obj(&make_shg(eps0, d33_0 + hd), &mut ctx) - eval_obj(&make_shg(eps0, d33_0 - hd), &mut ctx))
            / (2.0 * hd);
        let rel_d = (rep.gradients[0][0] - fd_d).abs() / fd_d.abs().max(1e-30);
        assert!(rel_d < 1e-6, "{label} dJ/dd33 adj={:e} vs FD={fd_d:e} rel={rel_d:e}", rep.gradients[0][0]);

        let he = 1e-4;
        let fd_e = (eval_obj(&make_shg(eps0 + he, d33_0), &mut ctx) - eval_obj(&make_shg(eps0 - he, d33_0), &mut ctx))
            / (2.0 * he);
        let rel_e = (rep.gradients[1][0] - fd_e).abs() / fd_e.abs().max(1e-30);
        assert!(rel_e < 1e-6, "{label} dJ/deps_r adj={:e} vs FD={fd_e:e} rel={rel_e:e}", rep.gradients[1][0]);
    }
}

fn nl_modes_2d_setup() -> (MeshedGeom, Mesh, femcore::topology::ShapeVelocityField) {
    let mut m2 = Model::new_2d();
    m2.param("W", 0.70e-6);
    let clad = m2.rect("c0", (-1.1e-6, -0.9e-6), (1.1e-6, 0.9e-6));
    let core = m2.rect("c1", ("-W * 0.5", -0.22e-6), ("W * 0.5", 0.22e-6));
    m2.overlay(&[("clad", clad), ("core", core)]);

    let ev = evaluate(&m2.list).unwrap();
    let meshed = mesh_geom_2d(ev, &GeomMeshOpts::new(0.18e-6)).unwrap();
    let mesh = meshed.into_exchange_mesh().unwrap();
    let vel_w = compute_shape_velocity(&m2.list, &meshed.eval, &mesh, "W", None).unwrap();
    (meshed, mesh, vel_w)
}

fn nl_modes_spec(eps_core: f64, n2: f64, beta_tpa: f64, power_w: f64) -> ProblemSpec {
    let freq0 = C0 / 1.55e-6;
    let mut s = ProblemSpec::new("ems", 2, "nonlinear_modes");
    s.study.params = json!({
        "freq": freq0,
        "n_target": 2.45,
        "mode_index": 1,
        "powers_w": [0.0, power_w],
        "rtol": 1e-12
    });
    s.materials.insert("clad".into(), MaterialAssign::Props([("eps_r".into(), 1.444_f64.powi(2))].into()));
    s.materials.insert(
        "core".into(),
        MaterialAssign::Props([("eps_r".into(), eps_core), ("n_2".into(), n2), ("beta_tpa".into(), beta_tpa)].into()),
    );
    s
}

#[test]
fn nonlinear_modes_neff_and_determinism_match_fd_below_1e_6() {
    let (meshed, mesh, vel_w) = nl_modes_2d_setup();
    let resolver = GeomResolver(&meshed);
    let mut ctx = Ctx::new(&resolver);

    let eps0 = 3.476_f64.powi(2);
    let n2_0 = 5.5e-18;
    let tpa0 = 5.5e-12;
    let power_w = 100.0;
    let spec0 = nl_modes_spec(eps0, n2_0, tpa0, power_w);

    let obj = SensitivityObjective::EffectiveIndex { mode: 0, target_neff: Some(2.35) };
    let mut req = SensitivityRequest::new(
        obj.clone(),
        vec![
            DesignParam::ParamVar { name: "W".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "core".into(), property: "n_2".into(), min: None, max: None },
        ],
    );
    req.shape_velocities.insert("W".into(), vel_w.clone());
    let rep = Ems.sensitivity(&mesh, &spec0, &mut ctx, &req).unwrap();

    let eval_obj = |mc: &Mesh, sp: &ProblemSpec, cr: &mut Ctx| {
        let rq = SensitivityRequest::new(
            obj.clone(),
            vec![DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None }],
        );
        Ems.sensitivity(mc, sp, cr, &rq).unwrap().objective
    };

    let hw = 1e-11;
    let fd_w = (eval_obj(&displace_mesh(&mesh, hw, &vel_w).unwrap(), &spec0, &mut ctx)
        - eval_obj(&displace_mesh(&mesh, -hw, &vel_w).unwrap(), &spec0, &mut ctx))
        / (2.0 * hw);
    let rel_w = (rep.gradients[0][0] - fd_w).abs() / fd_w.abs();
    assert!(rel_w < 1e-6, "nonlinear_modes dJ/dW adj={:e} vs FD={fd_w:e} rel={rel_w:e}", rep.gradients[0][0]);

    let he = 1e-4;
    let fd_eps = (eval_obj(&mesh, &nl_modes_spec(eps0 + he, n2_0, tpa0, power_w), &mut ctx)
        - eval_obj(&mesh, &nl_modes_spec(eps0 - he, n2_0, tpa0, power_w), &mut ctx))
        / (2.0 * he);
    let rel_eps = (rep.gradients[1][0] - fd_eps).abs() / fd_eps.abs();
    assert!(rel_eps < 1e-6, "nonlinear_modes dJ/deps_r adj={:e} vs FD={fd_eps:e} rel={rel_eps:e}", rep.gradients[1][0]);

    let hn2 = 1e-4 * n2_0;
    let fd_n2 = (eval_obj(&mesh, &nl_modes_spec(eps0, n2_0 + hn2, tpa0, power_w), &mut ctx)
        - eval_obj(&mesh, &nl_modes_spec(eps0, n2_0 - hn2, tpa0, power_w), &mut ctx))
        / (2.0 * hn2);
    let rel_n2 = (rep.gradients[2][0] - fd_n2).abs() / fd_n2.abs();
    assert!(rel_n2 < 1e-6, "nonlinear_modes dJ/dn_2 adj={:e} vs FD={fd_n2:e} rel={rel_n2:e}", rep.gradients[2][0]);
}

#[test]
fn nonlinear_adjoints_thread_determinism_0_ulp() {
    if std::env::var("NYX_NL_ADJ_DET_CHILD").ok().as_deref() == Some("1") {
        let (m3, mesh3, vel_w3) = chi3_3d_setup();
        let res3 = GeomResolver(&m3);
        let mut ctx3 = Ctx::new(&res3);
        let s3 = chi3_3d_spec(4.0, 1.5e-15, 0.5);
        let mut req3 = SensitivityRequest::new(
            SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: Some(0), target: None },
            vec![
                DesignParam::ParamVar { name: "W".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "core".into(), property: "n_2".into(), min: None, max: None },
            ],
        );
        req3.shape_velocities.insert("W".into(), vel_w3);
        let rep3 = Ems.sensitivity(&mesh3, &s3, &mut ctx3, &req3).unwrap();

        let (m2, mesh2, vel_w2) = nl_modes_2d_setup();
        let res2 = GeomResolver(&m2);
        let mut ctx2 = Ctx::new(&res2);
        let s2 = nl_modes_spec(3.476_f64.powi(2), 5.5e-18, 5.5e-12, 100.0);
        let mut req2 = SensitivityRequest::new(
            SensitivityObjective::EffectiveIndex { mode: 0, target_neff: None },
            vec![
                DesignParam::ParamVar { name: "W".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "core".into(), property: "n_2".into(), min: None, max: None },
            ],
        );
        req2.shape_velocities.insert("W".into(), vel_w2);
        let rep2 = Ems.sensitivity(&mesh2, &s2, &mut ctx2, &req2).unwrap();

        let mut bits = Vec::new();
        for &v in std::iter::once(&rep3.objective)
            .chain(rep3.flat_gradient.iter())
            .chain(std::iter::once(&rep2.objective))
            .chain(rep2.flat_gradient.iter())
        {
            bits.push(format!("{:016x}", v.to_bits()));
        }
        println!("NL_ADJ_BITS={}", bits.join(","));
        return;
    }

    let exe = std::env::current_exe().unwrap();
    let run_with = |threads: &str| -> String {
        let out = Command::new(&exe)
            .arg("--exact")
            .arg("nonlinear_adjoints::nonlinear_adjoints_thread_determinism_0_ulp")
            .arg("--nocapture")
            .env("NYX_NL_ADJ_DET_CHILD", "1")
            .env("NYX_THREADS", threads)
            .env("RAYON_NUM_THREADS", threads)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "child failed for NYX_THREADS={threads}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8_lossy(&out.stdout)
            .lines()
            .find_map(|l| l.strip_prefix("NL_ADJ_BITS="))
            .expect("missing NL_ADJ_BITS marker")
            .to_string()
    };

    let b1 = run_with("1");
    let b8 = run_with("8");
    assert_eq!(
        b1, b8,
        "nonlinear_driven & nonlinear_modes adjoints must be 0-ULP deterministic across NYX_THREADS=1 vs 8"
    );
}
