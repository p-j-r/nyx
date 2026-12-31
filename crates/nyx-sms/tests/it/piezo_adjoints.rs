// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Finite-difference vs discrete adjoint sensitivity verification for `nyx-sms`
//! coupled piezoelectric (`(u, phi)`) studies (`ADR 0152`):
//! * `PiezoStatic`: `Compliance` with traction load + potential BC (`E`, `e33`, `eps_r`, `ParamVar`)
//! * `PiezoEigenfrequency`: real Hermitian & viscoelastic QEP (`Eigenfrequency`, `QualityFactor`) + C4 doublet
//! * `Driven` piezo: 2-port `Transmission` (`|S_21|^2`), `SplitterBalance`, and `0-ULP` across threads

use femcore::mesh::SimplexMesh;
use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts, MeshedGeom};
use femcore::topology::{compute_shape_velocity, displace_mesh, ShapeVelocityField};
use geom::model::Model;
use nyx_physics::{
    BcSpec, Ctx, DesignParam, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, PropValue,
    SensitivityObjective, SensitivityRequest,
};
use nyx_sms::Sms;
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

struct TableResolver {
    domains: BTreeMap<String, Vec<i32>>,
    boundaries: BTreeMap<String, Vec<i32>>,
}

impl LabelResolver for TableResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        self.domains.get(region).cloned().ok_or_else(|| Error::invalid(format!("unknown domain '{region}'")))
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        self.boundaries.get(selector).cloned().ok_or_else(|| Error::invalid(format!("unknown boundary '{selector}'")))
    }
}

fn piezo_mat(e_mod: f64, nu: f64, rho: f64, eps_r: f64, e33: f64, eta: f64) -> MaterialAssign {
    let mut m = BTreeMap::new();
    m.insert("E".into(), PropValue::Scalar(e_mod));
    m.insert("nu".into(), PropValue::Scalar(nu));
    m.insert("rho".into(), PropValue::Scalar(rho));
    m.insert("eps_r".into(), PropValue::Scalar(eps_r));
    m.insert("eta".into(), PropValue::Scalar(eta));
    m.insert(
        "piezo_e".into(),
        PropValue::Matrix3x6([
            [0.0, 0.0, 0.0, 0.0, -0.48, 0.0],
            [0.0, 0.0, 0.0, -0.48, 0.0, 0.0],
            [-0.58, -0.58, e33, 0.0, 0.0, 0.0],
        ]),
    );
    MaterialAssign::PropsTensor(m)
}

#[test]
fn piezo_static_compliance_adjoints_match_fd_below_1e_6() {
    let mut m = Model::new_2d();
    m.param("H", 2.0e-4);
    let blk = m.rect("pzt", (0.0, 0.0), (8.0e-4, "H"));
    m.overlay(&[("pzt", blk)]);
    let ev0 = evaluate(&m.list).unwrap();
    let meshed = mesh_geom_2d(ev0, &GeomMeshOpts::new(6.0e-5)).unwrap();
    let mesh = meshed.into_exchange_mesh().unwrap();
    let vel_h = compute_shape_velocity(&m.list, &meshed.eval, &mesh, "H", None).unwrap();
    let resolver = TestResolver(&meshed);
    let mut ctx = Ctx::new(&resolver);

    let ym0 = 1.6e11;
    let eps0 = 10.1;
    let e33_0 = 1.55;
    let target = None;

    let make_spec = |ym: f64, eps: f64, e33: f64| -> ProblemSpec {
        let mut s = ProblemSpec::new("sms", 2, "static");
        s.params = json!({ "piezoelectric": "on", "plane": "strain" });
        s.materials.insert("pzt".into(), piezo_mat(ym, 0.28, 3260.0, eps, e33, 0.0));
        s.bcs.push(BcSpec { on: "plane(x = 0)".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) });
        s.bcs.push(BcSpec { on: "plane(z = 0)".into(), kind: "ground".into(), params: json!({}) });
        s.bcs.push(BcSpec {
            on: "plane(z = 0.0002)".into(),
            kind: "potential".into(),
            params: json!({ "value": 25.0 }),
        });
        s.bcs.push(BcSpec {
            on: "plane(x = 0.0008)".into(),
            kind: "load".into(),
            params: json!({ "traction": [0.0, 0.0, -5.0e5] }),
        });
        s
    };

    let spec0 = make_spec(ym0, eps0, e33_0);
    let mut req = SensitivityRequest::new(
        SensitivityObjective::Compliance { target },
        vec![
            DesignParam::ParamVar { name: "H".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "E".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "eps_r".into(), min: None, max: None },
        ],
    );
    req.shape_velocities.insert("H".into(), vel_h.clone());
    let rep = Sms.sensitivity(&mesh, &spec0, &mut ctx, &req).unwrap();

    let eval_obj = |mc: &Mesh, sp: &ProblemSpec, cr: &mut Ctx| {
        let rq = SensitivityRequest::new(
            SensitivityObjective::Compliance { target },
            vec![DesignParam::MaterialScalar { region: "pzt".into(), property: "E".into(), min: None, max: None }],
        );
        Sms.sensitivity(mc, sp, cr, &rq).unwrap().objective
    };

    let hh = 1e-9;
    let mp = displace_mesh(&mesh, hh, &vel_h).unwrap();
    let mm = displace_mesh(&mesh, -hh, &vel_h).unwrap();
    let fd_h = (eval_obj(&mp, &spec0, &mut ctx) - eval_obj(&mm, &spec0, &mut ctx)) / (2.0 * hh);
    let rel_h = (rep.gradients[0][0] - fd_h).abs() / fd_h.abs();
    assert!(rel_h < 1e-6, "piezo static dJ/dH adj={:e} vs FD={fd_h:e} rel={rel_h:e}", rep.gradients[0][0]);

    let he_m = 1e-4 * ym0;
    let fd_em = (eval_obj(&mesh, &make_spec(ym0 + he_m, eps0, e33_0), &mut ctx)
        - eval_obj(&mesh, &make_spec(ym0 - he_m, eps0, e33_0), &mut ctx))
        / (2.0 * he_m);
    let rel_em = (rep.gradients[1][0] - fd_em).abs() / fd_em.abs();
    assert!(rel_em < 1e-6, "piezo static dJ/dE adj={:e} vs FD={fd_em:e} rel={rel_em:e}", rep.gradients[1][0]);

    let he33 = 1e-4;
    let fd_e33 = (eval_obj(&mesh, &make_spec(ym0, eps0, e33_0 + he33), &mut ctx)
        - eval_obj(&mesh, &make_spec(ym0, eps0, e33_0 - he33), &mut ctx))
        / (2.0 * he33);
    let rel_e33 = (rep.gradients[2][0] - fd_e33).abs() / fd_e33.abs();
    assert!(rel_e33 < 1e-6, "piezo static dJ/de33 adj={:e} vs FD={fd_e33:e} rel={rel_e33:e}", rep.gradients[2][0]);

    let heps = 1e-4;
    let fd_eps = (eval_obj(&mesh, &make_spec(ym0, eps0 + heps, e33_0), &mut ctx)
        - eval_obj(&mesh, &make_spec(ym0, eps0 - heps, e33_0), &mut ctx))
        / (2.0 * heps);
    let rel_eps = (rep.gradients[3][0] - fd_eps).abs() / fd_eps.abs();
    assert!(rel_eps < 1e-6, "piezo static dJ/deps_r adj={:e} vs FD={fd_eps:e} rel={rel_eps:e}", rep.gradients[3][0]);
}

/// C4-symmetric 3D square piezo column `[0, L] x [-w/2, w/2]^2` with domain 1 = `band_y` and 2 = `band_z`.
fn c4_piezo_bar_mesh(length: f64, width: f64, nx: usize) -> SimplexMesh {
    let half = 0.5 * width;
    let dx = length / nx as f64;
    let mut points = Vec::new();
    for ix in 0..=nx {
        let x = ix as f64 * dx;
        for iz in 0..=2usize {
            let z = (iz as f64 - 1.0) * half;
            for iy in 0..=2usize {
                let y = (iy as f64 - 1.0) * half;
                points.extend_from_slice(&[x, y, z]);
            }
        }
    }
    let vid = |ix: usize, iy: usize, iz: usize| -> u32 { ((ix * 9) + (iz * 3) + iy) as u32 };
    let quad_vid = |ix: usize, rot: usize, ux: usize, uy: usize, uz: usize| -> u32 {
        let (iy, iz) = match rot {
            0 => (1 + uy, 1 + uz),
            1 => (1 - uz, 1 + uy),
            2 => (1 - uy, 1 - uz),
            3 => (1 + uz, 1 - uy),
            _ => unreachable!(),
        };
        vid(ix + ux, iy, iz)
    };
    type KuhnTet = ([usize; 3], [usize; 3], [usize; 3], [usize; 3]);
    const KUHN: [KuhnTet; 6] = [
        ([0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]),
        ([0, 0, 0], [1, 0, 0], [1, 1, 1], [1, 0, 1]),
        ([0, 0, 0], [0, 1, 0], [1, 1, 1], [1, 1, 0]),
        ([0, 0, 0], [0, 1, 0], [0, 1, 1], [1, 1, 1]),
        ([0, 0, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1]),
        ([0, 0, 0], [0, 0, 1], [1, 1, 1], [0, 1, 1]),
    ];
    let mut cells = Vec::new();
    let mut cell_labels = Vec::new();
    for ix in 0..nx {
        for rot in 0..4usize {
            for &(p0, p1, p2, p3) in &KUHN {
                let tet = [
                    quad_vid(ix, rot, p0[0], p0[1], p0[2]),
                    quad_vid(ix, rot, p1[0], p1[1], p1[2]),
                    quad_vid(ix, rot, p2[0], p2[1], p2[2]),
                    quad_vid(ix, rot, p3[0], p3[1], p3[2]),
                ];
                let yc: f64 = tet.iter().map(|&v| 0.25 * points[3 * v as usize + 1]).sum();
                let zc: f64 = tet.iter().map(|&v| 0.25 * points[3 * v as usize + 2]).sum();
                cells.extend_from_slice(&tet);
                cell_labels.push(if yc.abs() > zc.abs() { 1 } else { 2 });
            }
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for rot in 0..4usize {
        let (v00, v10, v11, v01) = (
            quad_vid(0, rot, 0, 0, 0),
            quad_vid(0, rot, 0, 1, 0),
            quad_vid(0, rot, 0, 1, 1),
            quad_vid(0, rot, 0, 0, 1),
        );
        facets.extend_from_slice(&[v00, v11, v10, v00, v01, v11]);
        facet_labels.extend_from_slice(&[1, 1]);
    }
    SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels)
}

fn setup_2d_piezo_eigen_geom() -> (MeshedGeom, Mesh, ShapeVelocityField) {
    let mut m = Model::new_2d();
    m.param("H", 2.0e-4);
    let blk = m.rect("pzt", (0.0, 0.0), (5.0e-4, "H"));
    m.overlay(&[("pzt", blk)]);
    let ev0 = evaluate(&m.list).unwrap();
    let meshed = mesh_geom_2d(ev0, &GeomMeshOpts::new(8.0e-5)).unwrap();
    let mesh = meshed.into_exchange_mesh().unwrap();
    let vel_h = compute_shape_velocity(&m.list, &meshed.eval, &mesh, "H", None).unwrap();
    (meshed, mesh, vel_h)
}

fn make_2d_piezo_eigen_spec(ym: f64, rho: f64, eps_r: f64, e33: f64, eta: f64) -> ProblemSpec {
    let mut s = ProblemSpec::new("sms", 1, "eigenfrequency");
    s.study.params = json!({ "n_modes": 3, "f_search": 0.0 });
    s.params = json!({ "piezoelectric": "on", "plane": "strain" });
    s.materials.insert("pzt".into(), piezo_mat(ym, 0.28, rho, eps_r, e33, eta));
    s.bcs.push(BcSpec { on: "plane(x = 0)".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) });
    s.bcs.push(BcSpec { on: "plane(z = 0)".into(), kind: "ground".into(), params: json!({}) });
    s
}

#[test]
fn piezo_eigen_hermitian_adjoints_match_fd_below_1e_6() {
    let (meshed, mesh, vel_h) = setup_2d_piezo_eigen_geom();
    let resolver = TestResolver(&meshed);
    let mut ctx = Ctx::new(&resolver);

    let (ym0, rho0, eps0, e33_0) = (1.6e11, 3260.0, 10.1, 1.55);
    let spec_re = make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0, 0.0);
    let mut req_re = SensitivityRequest::new(
        SensitivityObjective::Eigenfrequency { mode: 0, target_hz: None, scale_hz: None },
        vec![
            DesignParam::ParamVar { name: "H".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "E".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None },
        ],
    );
    req_re.shape_velocities.insert("H".into(), vel_h.clone());
    let rep_re = Sms.sensitivity(&mesh, &spec_re, &mut ctx, &req_re).unwrap();

    let eval_f = |mc: &Mesh, sp: &ProblemSpec, basis: Option<_>, c_ref: &mut Ctx| {
        let mut rq = SensitivityRequest::new(
            SensitivityObjective::Eigenfrequency { mode: 0, target_hz: None, scale_hz: None },
            vec![DesignParam::MaterialScalar { region: "pzt".into(), property: "E".into(), min: None, max: None }],
        );
        rq.reference_modes = basis;
        Sms.sensitivity(mc, sp, c_ref, &rq).unwrap().objective
    };

    let hh = 1e-9;
    let mp = displace_mesh(&mesh, hh, &vel_h).unwrap();
    let mm = displace_mesh(&mesh, -hh, &vel_h).unwrap();
    let fd_h = (eval_f(&mp, &spec_re, rep_re.mode_basis.clone(), &mut ctx)
        - eval_f(&mm, &spec_re, rep_re.mode_basis.clone(), &mut ctx))
        / (2.0 * hh);
    assert!((rep_re.gradients[0][0] - fd_h).abs() / fd_h.abs() < 1e-6);

    let he33 = 1e-5;
    let fd_e33 = (eval_f(
        &mesh,
        &make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0 + he33, 0.0),
        rep_re.mode_basis.clone(),
        &mut ctx,
    ) - eval_f(
        &mesh,
        &make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0 - he33, 0.0),
        rep_re.mode_basis.clone(),
        &mut ctx,
    )) / (2.0 * he33);
    assert!((rep_re.gradients[2][0] - fd_e33).abs() / fd_e33.abs() < 1e-6);
}

#[test]
fn piezo_eigen_damped_qep_adjoints_match_fd_below_1e_6() {
    let (meshed, mesh, _vel_h) = setup_2d_piezo_eigen_geom();
    let resolver = TestResolver(&meshed);
    let mut ctx = Ctx::new(&resolver);

    // Viscoelastic damped QEP check (`eta = 80.0`, `Q ~ 300`).
    let (ym0, rho0, eps0, e33_0, eta0) = (1.6e11, 3260.0, 10.1, 1.55, 80.0);
    let spec_q = make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0, eta0);
    let req_q = SensitivityRequest::new(
        SensitivityObjective::QualityFactor { mode: 0, inverse: false },
        vec![
            DesignParam::MaterialScalar { region: "pzt".into(), property: "eta".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "E".into(), min: None, max: None },
        ],
    );
    let rep_q = Sms.sensitivity(&mesh, &spec_q, &mut ctx, &req_q).unwrap();

    let eval_q = |sp: &ProblemSpec, c_ref: &mut Ctx| {
        let mut rq = SensitivityRequest::new(
            SensitivityObjective::QualityFactor { mode: 0, inverse: false },
            vec![DesignParam::MaterialScalar { region: "pzt".into(), property: "eta".into(), min: None, max: None }],
        );
        rq.reference_modes = rep_q.mode_basis.clone();
        Sms.sensitivity(&mesh, sp, c_ref, &rq).unwrap().objective
    };
    let heta = 3e-4 * eta0;
    let fd_eta = (eval_q(&make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0, eta0 + heta), &mut ctx)
        - eval_q(&make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0, eta0 - heta), &mut ctx))
        / (2.0 * heta);
    let rel_eta = (rep_q.gradients[0][0] - fd_eta).abs() / fd_eta.abs();
    assert!(rel_eta < 1e-6, "piezo QEP dQ/deta adj={:e} vs FD={fd_eta:e} rel={rel_eta:e}", rep_q.gradients[0][0]);

    // Proportional step `1e-3 * e33_0` sits at the central-FD U-curve minimum for `Q ~ 300`,
    // balancing `O(h^2)` truncation against `Im(f)` cancellation noise across mesh refinements.
    let he33_q = 1e-3 * e33_0;
    let fd_q_e33 = (eval_q(&make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0 + he33_q, eta0), &mut ctx)
        - eval_q(&make_2d_piezo_eigen_spec(ym0, rho0, eps0, e33_0 - he33_q, eta0), &mut ctx))
        / (2.0 * he33_q);
    let rel_q_e33 = (rep_q.gradients[1][0] - fd_q_e33).abs() / fd_q_e33.abs();
    assert!(rel_q_e33 < 1e-6, "piezo QEP dQ/de33 adj={:e} vs FD={fd_q_e33:e} rel={rel_q_e33:e}", rep_q.gradients[1][0]);
}

#[test]
fn piezo_eigen_c4_doublet_adjoints_match_fd_below_1e_6() {
    // Degenerate C4 bending doublet on 3D square piezo column (axis along x)
    let sx = c4_piezo_bar_mesh(0.4, 0.1, 4);
    let mesh3 = Mesh::from_solver_mesh(&sx).unwrap();
    let mut res3 = TableResolver { domains: BTreeMap::new(), boundaries: BTreeMap::new() };
    res3.domains.insert("band_y".into(), vec![1]);
    res3.domains.insert("band_z".into(), vec![2]);
    res3.boundaries.insert("clamp".into(), vec![1]);
    let mut ctx3 = Ctx::new(&res3);

    let c4_piezo_mat = || {
        let mut mp = BTreeMap::new();
        mp.insert("E".into(), PropValue::Scalar(1.6e11));
        mp.insert("nu".into(), PropValue::Scalar(0.28));
        mp.insert("rho".into(), PropValue::Scalar(2330.0));
        mp.insert("eps_r".into(), PropValue::Scalar(9.5));
        mp.insert(
            "piezo_e".into(),
            PropValue::Matrix3x6([
                [1.55, -0.58, -0.58, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.0, 0.0, -0.48],
                [0.0, 0.0, 0.0, 0.0, -0.48, 0.0],
            ]),
        );
        MaterialAssign::PropsTensor(mp)
    };
    let mut spec3 = ProblemSpec::new("sms", 1, "eigenfrequency");
    spec3.study.params = json!({ "n_modes": 4, "f_search": 0.0 });
    spec3.params = json!({ "piezoelectric": "on" });
    spec3.materials.insert("band_y".into(), c4_piezo_mat());
    spec3.materials.insert("band_z".into(), c4_piezo_mat());
    spec3.bcs.push(BcSpec {
        on: "clamp".into(),
        kind: "fixed".into(),
        params: json!({ "ux": 0.0, "uy": 0.0, "uz": 0.0 }),
    });
    spec3.bcs.push(BcSpec { on: "clamp".into(), kind: "ground".into(), params: json!({}) });

    let nv3 = sx.n_points();
    let vel_vy = ShapeVelocityField {
        dim: 3,
        vertex_vel: (0..nv3).map(|i| [0.0, sx.points[3 * i + 1], 0.0]).collect(),
        edge_mid_vel: Vec::new(),
    };
    for mode in [0usize, 1usize] {
        let mut rq = SensitivityRequest::new(
            SensitivityObjective::Eigenfrequency { mode, target_hz: None, scale_hz: None },
            vec![DesignParam::ParamVar { name: "vy".into(), min: None, max: None }],
        );
        rq.shape_velocities.insert("vy".into(), vel_vy.clone());
        let rep = Sms.sensitivity(&mesh3, &spec3, &mut ctx3, &rq).unwrap();
        assert_eq!(rep.aux_scalars.get("degenerate_cluster_size").copied(), Some(2.0));
        let hv = 5e-4;
        let mut eval3 = |mc: &Mesh| {
            let mut r = SensitivityRequest::new(
                SensitivityObjective::Eigenfrequency { mode, target_hz: None, scale_hz: None },
                vec![DesignParam::MaterialScalar {
                    region: "band_z".into(),
                    property: "rho".into(),
                    min: None,
                    max: None,
                }],
            );
            let _ = &mut r;
            Sms.sensitivity(mc, &spec3, &mut ctx3, &r).unwrap().objective
        };
        let fd = (-3.0 * rep.objective + 4.0 * eval3(&displace_mesh(&mesh3, hv, &vel_vy).unwrap())
            - eval3(&displace_mesh(&mesh3, 2.0 * hv, &vel_vy).unwrap()))
            / (2.0 * hv);
        let rel = (rep.gradients[0][0] - fd).abs() / fd.abs();
        assert!(
            rel < 1e-6,
            "piezo doublet mode {mode} d(f)/d(vy) adj={:e} vs FD={fd:e} rel={rel:e}",
            rep.gradients[0][0]
        );
    }
}

/// 2D 2-port piezoelectric bar `[0, length] x [0, height]` with disjoint boundaries:
/// * `1` (`ground`): `z = 0`
/// * `2` (`p1`): `z = height`, `x in [0, length * 0.4]`
/// * `3` (`p2`): `z = height`, `x in [length * 0.6, length]`
/// * `4` (`clamp`): `x = 0`, `z in [0, height * 0.5]` (disjoint from both `p1` and `p2` if needed, or clamp lower side)
fn two_port_piezo_mesh(length: f64, height: f64) -> SimplexMesh {
    let nx = 5usize;
    let nz = 2usize;
    let dx = length / nx as f64;
    let dz = height / nz as f64;
    let mut points = Vec::new();
    for iz in 0..=nz {
        for ix in 0..=nx {
            points.extend_from_slice(&[ix as f64 * dx, iz as f64 * dz]);
        }
    }
    let vid = |ix: usize, iz: usize| -> u32 { (iz * (nx + 1) + ix) as u32 };
    let mut cells = Vec::new();
    let mut cell_labels = Vec::new();
    for iz in 0..nz {
        for ix in 0..nx {
            let (v00, v10, v11, v01) = (vid(ix, iz), vid(ix + 1, iz), vid(ix + 1, iz + 1), vid(ix, iz + 1));
            cells.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
            cell_labels.extend_from_slice(&[1, 1]);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    // 1: ground along entire bottom edge z = 0
    for ix in 0..nx {
        facets.extend_from_slice(&[vid(ix, 0), vid(ix + 1, 0)]);
        facet_labels.push(1);
    }
    // 2: p1 on top z = height, segments ix = 0..2; 3: p2 on top z = height, segments ix = 3..5 (gap at ix=2..3)
    for ix in 0..2 {
        facets.extend_from_slice(&[vid(ix, nz), vid(ix + 1, nz)]);
        facet_labels.push(2);
    }
    for ix in 3..5 {
        facets.extend_from_slice(&[vid(ix, nz), vid(ix + 1, nz)]);
        facet_labels.push(3);
    }
    // 4: clamp left bottom segment x = 0, iz = 0..1
    facets.extend_from_slice(&[vid(0, 0), vid(0, 1)]);
    facet_labels.push(4);
    SimplexMesh::new(2, points, cells, cell_labels, facets, facet_labels)
}

fn build_driven_case(e_mod: f64, eps_r: f64, e33: f64, eta: f64) -> (SimplexMesh, Mesh, TableResolver, ProblemSpec) {
    let height = 2.0e-5;
    let length = 1.0e-4;
    let sx = two_port_piezo_mesh(length, height);
    let mesh = Mesh::from_solver_mesh(&sx).unwrap();
    let mut domains = BTreeMap::new();
    domains.insert("pzt".into(), vec![1]);
    let mut boundaries = BTreeMap::new();
    boundaries.insert("ground".into(), vec![1]);
    boundaries.insert("p1".into(), vec![2]);
    boundaries.insert("p2".into(), vec![3]);
    boundaries.insert("clamp".into(), vec![4]);
    let resolver = TableResolver { domains, boundaries };

    let mut spec = ProblemSpec::new("sms", 2, "driven");
    spec.study.params = json!({
        "f_min": 5.0e7,
        "f_max": 1.5e8,
        "n_points": 3
    });
    spec.params = json!({ "piezoelectric": "on", "plane": "strain" });
    spec.materials.insert("pzt".into(), piezo_mat(e_mod, 0.28, 3260.0, eps_r, e33, eta));
    spec.bcs.push(BcSpec { on: "clamp".into(), kind: "fixed".into(), params: json!({ "ux": 0.0, "uz": 0.0 }) });
    spec.bcs.push(BcSpec { on: "ground".into(), kind: "ground".into(), params: json!({}) });
    spec.bcs.push(BcSpec { on: "p1".into(), kind: "terminal".into(), params: json!({ "name": "port1", "Z_0": 50.0 }) });
    spec.bcs.push(BcSpec { on: "p2".into(), kind: "terminal".into(), params: json!({ "name": "port2", "Z_0": 75.0 }) });
    (sx, mesh, resolver, spec)
}

#[test]
fn piezo_driven_s21_splitter_and_determinism_match_fd_below_1e_6() {
    if let Ok(nt) = std::env::var("NYX_PIEZO_DRIVEN_THREADS") {
        let (_, mesh, resolver, spec) = build_driven_case(1.6e11, 10.1, 1.55, 1.2);
        let mut ctx = Ctx::new(&resolver);
        let rq = SensitivityRequest::new(
            SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: None, target: None },
            vec![
                DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "pzt".into(), property: "E".into(), min: None, max: None },
            ],
        );
        let rep = Sms.sensitivity(&mesh, &spec, &mut ctx, &rq).unwrap();
        print!("PIEZO_DETERM_{nt}:{:016x}:", rep.objective.to_bits());
        for g in &rep.flat_gradient {
            print!("{:016x},", g.to_bits());
        }
        println!();
        return;
    }

    let (ym0, eps0, e33_0, eta0) = (1.6e11, 10.1, 1.55, 1.2);
    let (sx, mesh, resolver, spec0) = build_driven_case(ym0, eps0, e33_0, eta0);
    let mut ctx = Ctx::new(&resolver);
    let nv = sx.n_points();
    let vel_h = ShapeVelocityField {
        dim: 2,
        vertex_vel: (0..nv).map(|i| [0.0, sx.points[2 * i + 1] / 2.0e-5, 0.0]).collect(),
        edge_mid_vel: Vec::new(),
    };

    // 1. Transmission |S_{21}|^2 wrt ParamVar, E, e33, eps_r, eta
    let mut req_t = SensitivityRequest::new(
        SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: Some(1), target: None },
        vec![
            DesignParam::ParamVar { name: "H".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "E".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "eps_r".into(), min: None, max: None },
            DesignParam::MaterialScalar { region: "pzt".into(), property: "eta".into(), min: None, max: None },
        ],
    );
    req_t.shape_velocities.insert("H".into(), vel_h.clone());
    let rep_t = Sms.sensitivity(&mesh, &spec0, &mut ctx, &req_t).unwrap();

    let eval_s21 = |mc: &Mesh, sp: &ProblemSpec, cr: &mut Ctx| {
        let rq = SensitivityRequest::new(
            SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: Some(1), target: None },
            vec![DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None }],
        );
        Sms.sensitivity(mc, sp, cr, &rq).unwrap().objective
    };

    let hh = 1e-10;
    let fd_h = (eval_s21(&displace_mesh(&mesh, hh, &vel_h).unwrap(), &spec0, &mut ctx)
        - eval_s21(&displace_mesh(&mesh, -hh, &vel_h).unwrap(), &spec0, &mut ctx))
        / (2.0 * hh);
    assert!((rep_t.gradients[0][0] - fd_h).abs() / fd_h.abs() < 1e-6);

    let he_m = 1e-4 * ym0;
    let fd_em = (eval_s21(&mesh, &build_driven_case(ym0 + he_m, eps0, e33_0, eta0).3, &mut ctx)
        - eval_s21(&mesh, &build_driven_case(ym0 - he_m, eps0, e33_0, eta0).3, &mut ctx))
        / (2.0 * he_m);
    assert!((rep_t.gradients[1][0] - fd_em).abs() / fd_em.abs() < 1e-6);

    let he33 = 1e-5;
    let fd_e33 = (eval_s21(&mesh, &build_driven_case(ym0, eps0, e33_0 + he33, eta0).3, &mut ctx)
        - eval_s21(&mesh, &build_driven_case(ym0, eps0, e33_0 - he33, eta0).3, &mut ctx))
        / (2.0 * he33);
    assert!((rep_t.gradients[2][0] - fd_e33).abs() / fd_e33.abs() < 1e-6);

    let heps = 1e-4;
    let fd_eps = (eval_s21(&mesh, &build_driven_case(ym0, eps0 + heps, e33_0, eta0).3, &mut ctx)
        - eval_s21(&mesh, &build_driven_case(ym0, eps0 - heps, e33_0, eta0).3, &mut ctx))
        / (2.0 * heps);
    assert!((rep_t.gradients[3][0] - fd_eps).abs() / fd_eps.abs() < 1e-6);

    let heta = 1e-5;
    let fd_eta = (eval_s21(&mesh, &build_driven_case(ym0, eps0, e33_0, eta0 + heta).3, &mut ctx)
        - eval_s21(&mesh, &build_driven_case(ym0, eps0, e33_0, eta0 - heta).3, &mut ctx))
        / (2.0 * heta);
    assert!((rep_t.gradients[4][0] - fd_eta).abs() / fd_eta.abs() < 1e-6);

    // 2. Multi-frequency SplitterBalance check
    let obj_sb = SensitivityObjective::SplitterBalance {
        in_port: 0,
        out_ports: vec![0, 1],
        freq_index: None,
        targets: vec![0.4, 0.2],
    };
    let req_sb = SensitivityRequest::new(
        obj_sb.clone(),
        vec![DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None }],
    );
    let rep_sb = Sms.sensitivity(&mesh, &spec0, &mut ctx, &req_sb).unwrap();
    let eval_sb = |sp: &ProblemSpec, cr: &mut Ctx| {
        let rq = SensitivityRequest::new(
            obj_sb.clone(),
            vec![DesignParam::MaterialScalar { region: "pzt".into(), property: "e33".into(), min: None, max: None }],
        );
        Sms.sensitivity(&mesh, sp, cr, &rq).unwrap().objective
    };
    let fd_sb = (eval_sb(&build_driven_case(ym0, eps0, e33_0 + he33, eta0).3, &mut ctx)
        - eval_sb(&build_driven_case(ym0, eps0, e33_0 - he33, eta0).3, &mut ctx))
        / (2.0 * he33);
    assert!((rep_sb.gradients[0][0] - fd_sb).abs() / fd_sb.abs() < 1e-6);

    // 3. 0-ULP determinism across NYX_THREADS=1 vs 8
    let exe = std::env::current_exe().unwrap();
    let run_t = |t: &str| {
        let out = Command::new(&exe)
            .args([
                "--exact",
                "piezo_adjoints::piezo_driven_s21_splitter_and_determinism_match_fd_below_1e_6",
                "--nocapture",
            ])
            .env("NYX_THREADS", t)
            .env("NYX_PIEZO_DRIVEN_THREADS", t)
            .output()
            .unwrap();
        assert!(out.status.success());
        String::from_utf8_lossy(&out.stdout)
            .lines()
            .find(|l| l.starts_with(&format!("PIEZO_DETERM_{t}:")))
            .expect("missing determinism marker")
            .split_once(':')
            .unwrap()
            .1
            .to_string()
    };
    assert_eq!(run_t("1"), run_t("8"));
}
