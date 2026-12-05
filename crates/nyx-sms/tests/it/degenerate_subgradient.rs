// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification of Seyranian–Lund–Olhoff degenerate eigenvalue directional
//! subgradients (`ADR 0152`) on an exact C4-symmetric 3D cantilevered square bar.

use femcore::mesh::SimplexMesh;
use femcore::topology::{displace_mesh, ShapeVelocityField};
use nyx_physics::{
    BcSpec, Ctx, DesignParam, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, SensitivityObjective,
    SensitivityRequest,
};
use nyx_sms::Sms;
use serde_json::json;
use std::collections::BTreeMap;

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

fn props(pairs: &[(&str, f64)]) -> MaterialAssign {
    let mut m = BTreeMap::new();
    for &(k, v) in pairs {
        m.insert(k.to_string(), v);
    }
    MaterialAssign::Props(m)
}

/// Builds a strictly C4-symmetric cantilevered square bar `[0, length] x [-w/2, w/2]^2`
/// with domain 1 = `band_y` (`|y| > |z|`) and domain 2 = `band_z` (`|z| > |y|`), plus
/// boundary 1 = `clamp` on `x = 0`.
fn c4_square_bar_mesh(length: f64, width: f64, nx: usize) -> SimplexMesh {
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
    let point_xyz = |v: u32| -> [f64; 3] {
        let idx = v as usize * 3;
        [points[idx], points[idx + 1], points[idx + 2]]
    };

    // Map local (ux, uy, uz) in {0, 1}^3 of rotated quadrant `rot` in {0..4} around (y=0, z=0) to vertex id.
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

    // 6 positively-oriented Kuhn permutations partitioning [0, 1]^3 along diagonal (0,0,0)->(1,1,1).
    type KuhnTet = ([usize; 3], [usize; 3], [usize; 3], [usize; 3]);
    const KUHN: [KuhnTet; 6] = [
        ([0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]), // even: +1
        ([0, 0, 0], [1, 0, 0], [1, 1, 1], [1, 0, 1]), // odd swapped: +1
        ([0, 0, 0], [0, 1, 0], [1, 1, 1], [1, 1, 0]), // odd swapped: +1
        ([0, 0, 0], [0, 1, 0], [0, 1, 1], [1, 1, 1]), // even: +1
        ([0, 0, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1]), // even: +1
        ([0, 0, 0], [0, 0, 1], [1, 1, 1], [0, 1, 1]), // odd swapped: +1
    ];

    let mut cells = Vec::with_capacity(nx * 4 * 6 * 4);
    let mut cell_labels = Vec::with_capacity(nx * 4 * 6);
    for ix in 0..nx {
        for rot in 0..4usize {
            for &(p0, p1, p2, p3) in &KUHN {
                let tet = [
                    quad_vid(ix, rot, p0[0], p0[1], p0[2]),
                    quad_vid(ix, rot, p1[0], p1[1], p1[2]),
                    quad_vid(ix, rot, p2[0], p2[1], p2[2]),
                    quad_vid(ix, rot, p3[0], p3[1], p3[2]),
                ];
                let mut yc = 0.0;
                let mut zc = 0.0;
                for &v in &tet {
                    let xyz = point_xyz(v);
                    yc += 0.25 * xyz[1];
                    zc += 0.25 * xyz[2];
                }
                cells.extend_from_slice(&tet);
                cell_labels.push(if yc.abs() > zc.abs() { 1 } else { 2 });
            }
        }
    }

    // Clamp face x = 0: two triangles per quadrant, diagonal (0,0) -> (1,1) matches Kuhn ux=0 faces.
    let mut facets = Vec::with_capacity(4 * 2 * 3);
    let mut facet_labels = Vec::with_capacity(4 * 2);
    for rot in 0..4usize {
        let v00 = quad_vid(0, rot, 0, 0, 0);
        let v10 = quad_vid(0, rot, 0, 1, 0);
        let v11 = quad_vid(0, rot, 0, 1, 1);
        let v01 = quad_vid(0, rot, 0, 0, 1);
        facets.extend_from_slice(&[v00, v11, v10, v00, v01, v11]);
        facet_labels.extend_from_slice(&[1, 1]);
    }

    let simplex = SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels);
    simplex.check().expect("C4 bar mesh must pass integrity checks");
    simplex
}

#[test]
fn cantilever_bending_doublet_subgradients_match_one_sided_fd_below_1e_6() {
    let simplex = c4_square_bar_mesh(0.4, 0.1, 4);
    let n_by = simplex.cell_labels.iter().filter(|&&l| l == 1).count();
    let mesh = Mesh::from_solver_mesh(&simplex).unwrap();
    let mut resolver = TableResolver { domains: BTreeMap::new(), boundaries: BTreeMap::new() };
    resolver.domains.insert("band_y".into(), vec![1]);
    resolver.domains.insert("band_z".into(), vec![2]);
    resolver.boundaries.insert("clamp".into(), vec![1]);

    // Uniform transverse-y stretching velocity: [0, y, 0]
    let nv = simplex.n_points();
    let vel_vy = ShapeVelocityField {
        dim: 3,
        vertex_vel: (0..nv).map(|i| [0.0, simplex.points[3 * i + 1], 0.0]).collect(),
        edge_mid_vel: Vec::new(),
    };

    let ym0 = 1.6e11;
    let make_spec = |e_by: f64| -> ProblemSpec {
        let mut s = ProblemSpec::new("sms", 1, "eigenfrequency");
        s.study.params = json!({ "n_modes": 4, "f_search": 0.0 });
        s.materials.insert("band_y".into(), props(&[("E", e_by), ("nu", 0.28), ("rho", 2330.0)]));
        s.materials.insert("band_z".into(), props(&[("E", ym0), ("nu", 0.28), ("rho", 2330.0)]));
        s.bcs.push(BcSpec {
            on: "clamp".into(),
            kind: "fixed".into(),
            params: json!({ "ux": 0.0, "uy": 0.0, "uz": 0.0 }),
        });
        s
    };

    let rho0 = vec![0.5; n_by];
    let dir_one = vec![1.0; n_by];
    let make_topo_param = |rv: Vec<f64>| DesignParam::TopologyDensity {
        domain: "band_y".into(),
        property: None,
        filter_radius: 0.03,
        beta: 4.0,
        eta: 0.5,
        simp_penalty: 1.0,
        ramp_q: None,
        val_min: 0.5,
        val_max: 1.5,
        val_min_im: 0.0,
        val_max_im: 0.0,
        plasmon_damping: 0.0,
        initial_density: None,
        densities: rv,
    };

    let spec0 = make_spec(ym0);
    let mut ctx = Ctx::new(&resolver);
    let make_req = |mode: usize| {
        let mut r = SensitivityRequest::new(
            SensitivityObjective::Eigenfrequency { mode, target_hz: None, scale_hz: None },
            vec![
                DesignParam::ParamVar { name: "vy".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "band_y".into(), property: "E".into(), min: None, max: None },
                make_topo_param(rho0.clone()),
            ],
        );
        r.shape_velocities.insert("vy".into(), vel_vy.clone());
        r
    };

    let rep0 = Sms.sensitivity(&mesh, &spec0, &mut ctx, &make_req(0)).unwrap();
    let rep1 = Sms.sensitivity(&mesh, &spec0, &mut ctx, &make_req(1)).unwrap();

    assert_eq!(rep0.aux_scalars.get("degenerate_cluster_size").copied(), Some(2.0));
    assert_eq!(rep1.aux_scalars.get("degenerate_cluster_size").copied(), Some(2.0));
    let rel_deg = (rep1.objective - rep0.objective).abs() / rep0.objective.abs();
    assert!(rel_deg < 1e-11, "baseline doublet mismatch f0={} vs f1={}", rep0.objective, rep1.objective);

    // Helper for second-order one-sided positive step directional derivative (-3*f0 + 4*fh - f2h)/(2h).
    let eval_f = |m: &Mesh, sp: &ProblemSpec, params: Vec<DesignParam>, mode: usize, c_ref: &mut Ctx| {
        let rq = SensitivityRequest::new(
            SensitivityObjective::Eigenfrequency { mode, target_hz: None, scale_hz: None },
            params,
        );
        Sms.sensitivity(m, sp, c_ref, &rq).unwrap().objective
    };

    // 1. ParamVar (`vy`): symmetric y-stretch splits bending doublet at first order
    let dummy_mat =
        vec![DesignParam::MaterialScalar { region: "band_z".into(), property: "E".into(), min: None, max: None }];
    let hv = 1e-5;
    let mp1 = displace_mesh(&mesh, hv, &vel_vy).unwrap();
    let mp2 = displace_mesh(&mesh, 2.0 * hv, &vel_vy).unwrap();
    for (mode, rep) in [(0usize, &rep0), (1usize, &rep1)] {
        let fh = eval_f(&mp1, &spec0, dummy_mat.clone(), mode, &mut ctx);
        let f2h = eval_f(&mp2, &spec0, dummy_mat.clone(), mode, &mut ctx);
        let fd = (-3.0 * rep.objective + 4.0 * fh - f2h) / (2.0 * hv);
        let adj = rep.gradients[0][0];
        let rel = (adj - fd).abs() / fd.abs().max(rep.objective);
        assert!(rel < 1e-6, "ParamVar mode {mode} adj={adj:e} vs one-sided FD={fd:e} rel={rel:e}");
    }
    assert!(rep1.gradients[0][0] > rep0.gradients[0][0] + 1e-3 * rep0.objective);
    assert!((rep0.aux_scalars["degenerate_split_0_0"] - rep0.gradients[0][0]).abs() < 1e-11 * rep0.objective);
    assert!((rep0.aux_scalars["degenerate_split_0_1"] - rep1.gradients[0][0]).abs() < 1e-10 * rep0.objective);

    // 2. MaterialScalar (`band_y.E`)
    let he = 1e-4 * ym0;
    for (mode, rep) in [(0usize, &rep0), (1usize, &rep1)] {
        let fh = eval_f(&mesh, &make_spec(ym0 + he), dummy_mat.clone(), mode, &mut ctx);
        let f2h = eval_f(&mesh, &make_spec(ym0 + 2.0 * he), dummy_mat.clone(), mode, &mut ctx);
        let fd = (-3.0 * rep.objective + 4.0 * fh - f2h) / (2.0 * he);
        let adj = rep.gradients[1][0];
        let rel = (adj - fd).abs() / fd.abs();
        assert!(rel < 1e-6, "MaterialScalar mode {mode} adj={adj:e} vs FD={fd:e} rel={rel:e}");
    }
    assert!(rep1.gradients[1][0] > rep0.gradients[1][0]);

    // 3. TopologyDensity on `band_y` along uniform `+1` direction
    let hr = 1e-5;
    let rp1: Vec<f64> = rho0.iter().map(|&r| r + hr).collect();
    let rp2: Vec<f64> = rho0.iter().map(|&r| r + 2.0 * hr).collect();
    for (mode, rep) in [(0usize, &rep0), (1usize, &rep1)] {
        let fh = eval_f(&mesh, &spec0, vec![make_topo_param(rp1.clone())], mode, &mut ctx);
        let f2h = eval_f(&mesh, &spec0, vec![make_topo_param(rp2.clone())], mode, &mut ctx);
        let fd = (-3.0 * rep.objective + 4.0 * fh - f2h) / (2.0 * hr);
        let adj: f64 = rep.gradients[2].iter().zip(&dir_one).map(|(g, d)| g * d).sum();
        let rel = (adj - fd).abs() / fd.abs();
        assert!(rel < 1e-6, "TopologyDensity mode {mode} adj={adj:e} vs FD={fd:e} rel={rel:e}");
    }
    let proj_slope = 4.0 / (2.0 * (2.0_f64).tanh());
    assert!(
        (rep0.aux_scalars["degenerate_split_2_0"] * proj_slope - rep0.gradients[2].iter().sum::<f64>()).abs()
            < 1e-9 * rep0.objective
    );
    assert!(rep0.aux_scalars["degenerate_split_2_1"] > rep0.aux_scalars["degenerate_split_2_0"]);
}
