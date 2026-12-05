// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification of Seyranian–Lund–Olhoff degenerate eigenvalue directional
//! subgradients (`ADR 0152`) on an exact C4v-symmetric 2D square waveguide doublet.

use femcore::mesh::SimplexMesh;
use femcore::topology::{displace_mesh, ShapeVelocityField};
use nyx_ems::Ems;
use nyx_physics::{
    Ctx, DesignParam, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, SensitivityObjective,
    SensitivityRequest,
};
use serde_json::json;
use std::collections::BTreeMap;

struct TableResolver {
    domains: BTreeMap<String, Vec<i32>>,
}

impl LabelResolver for TableResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        self.domains.get(region).cloned().ok_or_else(|| Error::invalid(format!("unknown domain '{region}'")))
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        Err(Error::invalid(format!("unexpected boundary selector '{selector}'")))
    }
}

fn props(pairs: &[(&str, f64)]) -> MaterialAssign {
    let mut m = BTreeMap::new();
    for &(k, v) in pairs {
        m.insert(k.to_string(), v);
    }
    MaterialAssign::Props(m)
}

/// Builds an exact C4v-symmetric crossed-diagonal triangle mesh on `[0, size]^2` (`n x n` squares,
/// 4 triangles per square around its centroid) with domain 1 = `band_x` (`|x - c| > |y - c|`) and
/// domain 2 = `band_y` (`|y - c| > |x - c|`).
fn c4v_square_waveguide_mesh(size: f64, n: usize) -> SimplexMesh {
    assert!(n >= 2 && n.is_multiple_of(2), "even grid splits cleanly on square center axes");
    let h = size / n as f64;
    let nv_grid = (n + 1) * (n + 1);
    let mut points = Vec::with_capacity(2 * (nv_grid + n * n));
    for iy in 0..=n {
        for ix in 0..=n {
            points.push(ix as f64 * h);
            points.push(iy as f64 * h);
        }
    }
    for iy in 0..n {
        for ix in 0..n {
            points.push((ix as f64 + 0.5) * h);
            points.push((iy as f64 + 0.5) * h);
        }
    }
    let grid_vid = |ix: usize, iy: usize| -> u32 { (iy * (n + 1) + ix) as u32 };
    let cent_vid = |ix: usize, iy: usize| -> u32 { (nv_grid + iy * n + ix) as u32 };

    let half = 0.5 * size;
    let mut cells = Vec::with_capacity(4 * n * n * 3);
    let mut cell_labels = Vec::with_capacity(4 * n * n);
    let point_xy = |v: u32| -> [f64; 2] { [points[2 * v as usize], points[2 * v as usize + 1]] };

    for iy in 0..n {
        for ix in 0..n {
            let v00 = grid_vid(ix, iy);
            let v10 = grid_vid(ix + 1, iy);
            let v11 = grid_vid(ix + 1, iy + 1);
            let v01 = grid_vid(ix, iy + 1);
            let vc = cent_vid(ix, iy);
            for tri in [[v00, v10, vc], [v10, v11, vc], [v11, v01, vc], [v01, v00, vc]] {
                let cx = (point_xy(tri[0])[0] + point_xy(tri[1])[0] + point_xy(tri[2])[0]) / 3.0;
                let cy = (point_xy(tri[0])[1] + point_xy(tri[1])[1] + point_xy(tri[2])[1]) / 3.0;
                cells.extend_from_slice(&tri);
                cell_labels.push(if (cx - half).abs() > (cy - half).abs() { 1 } else { 2 });
            }
        }
    }

    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for ix in 0..n {
        facets.extend_from_slice(&[grid_vid(ix, 0), grid_vid(ix + 1, 0)]);
        facet_labels.push(1);
        facets.extend_from_slice(&[grid_vid(ix, n), grid_vid(ix + 1, n)]);
        facet_labels.push(1);
    }
    for iy in 0..n {
        facets.extend_from_slice(&[grid_vid(0, iy), grid_vid(0, iy + 1)]);
        facet_labels.push(1);
        facets.extend_from_slice(&[grid_vid(n, iy), grid_vid(n, iy + 1)]);
        facet_labels.push(1);
    }

    let simplex = SimplexMesh::new(2, points, cells, cell_labels, facets, facet_labels);
    simplex.check().expect("C4v square mesh must pass integrity checks");
    simplex
}

#[test]
fn square_waveguide_doublet_subgradients_match_one_sided_fd_below_1e_6() {
    let size = 1.2e-6;
    let simplex = c4v_square_waveguide_mesh(size, 4);
    let n_bx = simplex.cell_labels.iter().filter(|&&l| l == 1).count();
    let mesh = Mesh::from_solver_mesh(&simplex).unwrap();
    let mut domains = BTreeMap::new();
    domains.insert("band_x".into(), vec![1]);
    domains.insert("band_y".into(), vec![2]);
    let resolver = TableResolver { domains };

    let nv = simplex.n_points();
    let vel_lx = ShapeVelocityField {
        dim: 2,
        vertex_vel: (0..nv).map(|i| [simplex.points[2 * i] / size, 0.0, 0.0]).collect(),
        edge_mid_vel: Vec::new(),
    };

    let eps0 = 4.0;
    let make_spec = |eps_bx: f64| -> ProblemSpec {
        let mut s = ProblemSpec::new("ems", 1, "modes");
        s.study.params = json!({ "freq": 1.934e14, "n_modes": 4, "n_target": 2.0 });
        s.materials.insert("band_x".into(), props(&[("eps_r", eps_bx)]));
        s.materials.insert("band_y".into(), props(&[("eps_r", eps0)]));
        s
    };

    let rho0 = vec![0.5; n_bx];
    let make_topo = |rv: Vec<f64>| DesignParam::TopologyDensity {
        domain: "band_x".into(),
        property: None,
        filter_radius: 1.5e-7,
        beta: 4.0,
        eta: 0.5,
        simp_penalty: 1.0,
        ramp_q: None,
        val_min: 3.0,
        val_max: 5.0,
        val_min_im: 0.0,
        val_max_im: 0.0,
        plasmon_damping: 0.0,
        initial_density: None,
        densities: rv,
    };

    let spec0 = make_spec(eps0);
    let mut ctx = Ctx::new(&resolver);
    let make_req_pm = |mode: usize| {
        let mut r = SensitivityRequest::new(
            SensitivityObjective::EffectiveIndex { mode, target_neff: None },
            vec![
                DesignParam::ParamVar { name: "Lx".into(), min: None, max: None },
                DesignParam::MaterialScalar { region: "band_x".into(), property: "eps_r".into(), min: None, max: None },
            ],
        );
        r.shape_velocities.insert("Lx".into(), vel_lx.clone());
        r
    };

    let rep0 = Ems.sensitivity(&mesh, &spec0, &mut ctx, &make_req_pm(0)).unwrap();
    let rep1 = Ems.sensitivity(&mesh, &spec0, &mut ctx, &make_req_pm(1)).unwrap();

    assert_eq!(rep0.aux_scalars.get("degenerate_cluster_size").copied(), Some(2.0));
    assert_eq!(rep1.aux_scalars.get("degenerate_cluster_size").copied(), Some(2.0));
    assert!(
        (rep1.objective - rep0.objective).abs() < 1e-11,
        "waveguide doublet mismatch neff0={} vs neff1={}",
        rep0.objective,
        rep1.objective
    );

    let eval_neff = |m: &Mesh, sp: &ProblemSpec, params: Vec<DesignParam>, mode: usize, c_ref: &mut Ctx| {
        let rq = SensitivityRequest::new(SensitivityObjective::EffectiveIndex { mode, target_neff: None }, params);
        Ems.sensitivity(m, sp, c_ref, &rq).unwrap().objective
    };

    // 1. ParamVar (`Lx`): x-stretch splits TE10 vs TE01; positive Lx preserves/increases neff of mode 0 more than mode 1
    let dummy_mat =
        vec![DesignParam::MaterialScalar { region: "band_y".into(), property: "eps_r".into(), min: None, max: None }];
    let hl = 1e-10;
    let mp1 = displace_mesh(&mesh, hl, &vel_lx).unwrap();
    let mp2 = displace_mesh(&mesh, 2.0 * hl, &vel_lx).unwrap();
    for (mode, rep) in [(0usize, &rep0), (1usize, &rep1)] {
        let nh = eval_neff(&mp1, &spec0, dummy_mat.clone(), mode, &mut ctx);
        let n2h = eval_neff(&mp2, &spec0, dummy_mat.clone(), mode, &mut ctx);
        let fd = (-3.0 * rep.objective + 4.0 * nh - n2h) / (2.0 * hl);
        let adj = rep.gradients[0][0];
        let rel = (adj - fd).abs() / fd.abs().max(1e6);
        assert!(rel < 1e-6, "ParamVar mode {mode} adj={adj:e} vs FD={fd:e} rel={rel:e}");
    }
    assert!(rep0.gradients[0][0] > rep1.gradients[0][0] + 1e3);

    // 2. MaterialScalar (`band_x.eps_r`)
    let he = 1e-5;
    for (mode, rep) in [(0usize, &rep0), (1usize, &rep1)] {
        let nh = eval_neff(&mesh, &make_spec(eps0 + he), dummy_mat.clone(), mode, &mut ctx);
        let n2h = eval_neff(&mesh, &make_spec(eps0 + 2.0 * he), dummy_mat.clone(), mode, &mut ctx);
        let fd = (-3.0 * rep.objective + 4.0 * nh - n2h) / (2.0 * he);
        let adj = rep.gradients[1][0];
        let rel = (adj - fd).abs() / fd.abs();
        assert!(rel < 1e-6, "MaterialScalar mode {mode} adj={adj:e} vs FD={fd:e} rel={rel:e}");
    }
    assert!(rep0.gradients[1][0] > rep1.gradients[1][0] + 1e-3);

    // 3. TopologyDensity on `band_x` along uniform `+1` direction
    let make_req_topo = |mode: usize| {
        SensitivityRequest::new(
            SensitivityObjective::EffectiveIndex { mode, target_neff: None },
            vec![make_topo(rho0.clone())],
        )
    };
    let rep_t0 = Ems.sensitivity(&mesh, &spec0, &mut ctx, &make_req_topo(0)).unwrap();
    let rep_t1 = Ems.sensitivity(&mesh, &spec0, &mut ctx, &make_req_topo(1)).unwrap();
    let hr = 1e-5;
    let rp1: Vec<f64> = rho0.iter().map(|&r| r + hr).collect();
    let rp2: Vec<f64> = rho0.iter().map(|&r| r + 2.0 * hr).collect();
    for (mode, rep) in [(0usize, &rep_t0), (1usize, &rep_t1)] {
        let nh = eval_neff(&mesh, &spec0, vec![make_topo(rp1.clone())], mode, &mut ctx);
        let n2h = eval_neff(&mesh, &spec0, vec![make_topo(rp2.clone())], mode, &mut ctx);
        let fd = (-3.0 * rep.objective + 4.0 * nh - n2h) / (2.0 * hr);
        let adj: f64 = rep.gradients[0].iter().sum();
        let rel = (adj - fd).abs() / fd.abs();
        assert!(rel < 1e-6, "TopologyDensity mode {mode} adj={adj:e} vs FD={fd:e} rel={rel:e}");
    }
    assert!(rep_t0.aux_scalars["degenerate_split_0_0"] > rep_t0.aux_scalars["degenerate_split_0_1"] + 1e-3);
}
