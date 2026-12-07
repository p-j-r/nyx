// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification tests for Wave 2 PR 2 `nyx-dfs` capabilities:
//! - G2a-3: Axisymmetric `(r, z)` studies (`axisymmetric_electrostatic`, `axisymmetric_heat_stationary`,
//!   `axisymmetric_conduction`), spreading resistance (`1/(4ka)`, `8/(3*pi^2*k*a)`), coax capacitance, and `r >= -1e-12`.
//! - G2a-4: Per-flux `P_in <label> (W)` & total `P_in (W)` and per-terminal `Q <label> (C)` & `Q total (C)`.
//! - O7-1: Pennes bioheat perfusion (`w_b` / `perfusion`, `t_blood`) in stationary, axisymmetric, and transient heat.
//! - G1-2 / G2a-2: 2D curved `Tri6` support across `electrostatic`, `heat_stationary`, `heat_transient`, `conduction`,
//!   and axisymmetric curved shells (lifting the artificial 2D `R32` rejection).
//! - FR-S1-1 / O2-3: 2D `electrostatic` interior same-domain sheet `terminal`/`ground`/`potential` (`n == 2` edges)
//!   and 2D `singular_edges = "quarter_point"` tip enrichment.

use femcore::fem_mixed::gauss_legendre_1d;
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::SimplexMesh;
use nyx_dfs::electro::enrich_quarter_point_mesh;
use nyx_dfs::{solve_conduction, solve_electrostatics, solve_heat, Bc, BcKind, Dfs, Problem, Study, EPS0};
use nyx_physics::{
    BcSpec, CapacitanceMatrixData, Ctx, Discretisation, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec,
};
use serde_json::json;
use std::collections::BTreeMap;
use std::f64::consts::PI;

struct MapResolver {
    domains: BTreeMap<String, Vec<i32>>,
    boundaries: BTreeMap<String, Vec<i32>>,
}

impl MapResolver {
    fn new(doms: &[(&str, Vec<i32>)], bnds: &[(&str, Vec<i32>)]) -> Self {
        Self {
            domains: doms.iter().map(|(k, v)| ((*k).to_string(), v.clone())).collect(),
            boundaries: bnds.iter().map(|(k, v)| ((*k).to_string(), v.clone())).collect(),
        }
    }
}

impl LabelResolver for MapResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, nyx_physics::Error> {
        self.domains
            .get(region)
            .cloned()
            .ok_or_else(|| nyx_physics::Error::invalid(format!("unknown domain '{region}'")))
    }

    fn boundaries(&self, sel: &str) -> Result<Vec<i32>, nyx_physics::Error> {
        self.boundaries
            .get(sel)
            .cloned()
            .ok_or_else(|| nyx_physics::Error::invalid(format!("unknown boundary '{sel}'")))
    }
}

/// Builds a structured 2D triangular rectangle `[r0, r1] x [z0, z1]` with boundary labels:
/// `1`: `x = r0`, `2`: `x = r1`, `3`: `z = z0`, `4`: `z = z1`.
fn rect_rz_tri(r0: f64, r1: f64, z0: f64, z1: f64, nr: usize, nz: usize) -> Discretisation {
    let mut pts = Vec::with_capacity((nr + 1) * (nz + 1) * 2);
    for j in 0..=nz {
        let z = z0 + (z1 - z0) * (j as f64 / nz as f64);
        for i in 0..=nr {
            let r = r0 + (r1 - r0) * (i as f64 / nr as f64);
            pts.push(r);
            pts.push(z);
        }
    }
    let vid = |i: usize, j: usize| -> u32 { (j * (nr + 1) + i) as u32 };
    let mut cells = Vec::with_capacity(nr * nz * 6);
    let mut cell_labels = Vec::with_capacity(nr * nz * 2);
    for j in 0..nz {
        for i in 0..nr {
            let (v00, v10, v11, v01) = (vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1));
            cells.extend_from_slice(&[v00, v10, v11]);
            cell_labels.push(1);
            cells.extend_from_slice(&[v00, v11, v01]);
            cell_labels.push(1);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for j in 0..nz {
        facets.extend_from_slice(&[vid(0, j), vid(0, j + 1)]);
        facet_labels.push(1);
        facets.extend_from_slice(&[vid(nr, j), vid(nr, j + 1)]);
        facet_labels.push(2);
    }
    for i in 0..nr {
        facets.extend_from_slice(&[vid(i, 0), vid(i + 1, 0)]);
        facet_labels.push(3);
        facets.extend_from_slice(&[vid(i, nz), vid(i + 1, nz)]);
        facet_labels.push(4);
    }
    SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels)
}

/// Builds a 2D Quad mesh `[r0, r1] x [z0, z1]` with boundary labels `1` (`x=r0`), `2` (`x=r1`), `3` (`z=z0`), `4` (`z=z1`).
fn rect_rz_quad(r0: f64, r1: f64, z0: f64, z1: f64, nr: usize, nz: usize) -> Mesh {
    let mut cm = CellMesh::<2>::new();
    for j in 0..=nz {
        let z = z0 + (z1 - z0) * (j as f64 / nz as f64);
        for i in 0..=nr {
            let r = r0 + (r1 - r0) * (i as f64 / nr as f64);
            cm.points.push([r, z]);
        }
    }
    let vid = |i: usize, j: usize| -> u32 { (j * (nr + 1) + i) as u32 };
    for j in 0..nz {
        for i in 0..nr {
            cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], 1);
        }
    }
    for j in 0..nz {
        cm.push_facet(&[vid(0, j), vid(0, j + 1)], 1);
        cm.push_facet(&[vid(nr, j), vid(nr, j + 1)], 2);
    }
    for i in 0..nr {
        cm.push_facet(&[vid(i, 0), vid(i + 1, 0)], 3);
        cm.push_facet(&[vid(i, nz), vid(i + 1, nz)], 4);
    }
    Mesh::D2(cm)
}

/// Builds a 2D circular sector annulus `rho in [r_in, r_out]`, `angle in [a0, a1]` (`(rho cos a, rho sin a)`),
/// optionally projecting circular arc mid-edge nodes (`curved = true`).
/// Labels: `1` inner arc (`r_in`), `2` outer arc (`r_out`), `3` angle `a0`, `4` angle `a1`.
fn circular_annulus_tri(r_in: f64, r_out: f64, a0: f64, a1: f64, nr: usize, nt: usize, curved: bool) -> Discretisation {
    let mut pts = Vec::with_capacity((nr + 1) * (nt + 1) * 2);
    let mut ring_r = Vec::with_capacity(nr + 1);
    for i in 0..=nr {
        let r = r_in + (r_out - r_in) * (i as f64 / nr as f64);
        ring_r.push(r);
    }
    for j in 0..=nt {
        let a = a0 + (a1 - a0) * (j as f64 / nt as f64);
        let (ca, sa) = (a.cos(), a.sin());
        for &r in &ring_r {
            pts.push(r * ca);
            pts.push(r * sa);
        }
    }
    let vid = |i: usize, j: usize| -> u32 { (j * (nr + 1) + i) as u32 };
    let mut cells = Vec::with_capacity(nr * nt * 6);
    let mut cell_labels = Vec::with_capacity(nr * nt * 2);
    for j in 0..nt {
        for i in 0..nr {
            let (v00, v10, v11, v01) = (vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1));
            cells.extend_from_slice(&[v00, v10, v11]);
            cell_labels.push(1);
            cells.extend_from_slice(&[v00, v11, v01]);
            cell_labels.push(1);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for j in 0..nt {
        facets.extend_from_slice(&[vid(0, j), vid(0, j + 1)]);
        facet_labels.push(1);
        facets.extend_from_slice(&[vid(nr, j), vid(nr, j + 1)]);
        facet_labels.push(2);
    }
    for i in 0..nr {
        facets.extend_from_slice(&[vid(i, 0), vid(i + 1, 0)]);
        facet_labels.push(3);
        facets.extend_from_slice(&[vid(i, nt), vid(i + 1, nt)]);
        facet_labels.push(4);
    }
    let mut mesh = SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels);
    if curved {
        let mut nodes = Vec::new();
        for j in 0..nt {
            let am = a0 + (a1 - a0) * ((j as f64 + 0.5) / nt as f64);
            let (ca, sa) = (am.cos(), am.sin());
            for (i, &r) in ring_r.iter().enumerate() {
                nodes.push(([vid(i, j), vid(i, j + 1)], [r * ca, r * sa, 0.0]));
            }
        }
        mesh.set_edge_nodes(&nodes);
    }
    mesh
}

/// Builds a 2D graded quarter-disk `rho in [0, R_outer]`, `angle in [a0, a1]` with ring `i_a` at `r = a_disc` (if `r_far > a_disc`),
/// curved on circular arc edges (`curved = true`).
/// Labels: `1` (`angle = a1`, `r <= a_disc`), `2` (`angle = a1`, `r > a_disc`), `3` (`angle = a0`), `4` (`rho = R_outer`).
fn spreading_halfspace_tri(
    a_disc: f64,
    r_far: f64,
    n_disc: usize,
    n_ann: usize,
    nt: usize,
    curved: bool,
) -> (Discretisation, Vec<f64>) {
    // Cluster radial nodes strongly around rho = a_disc (corner flux singularity for isothermal disc)
    let mut radii = Vec::with_capacity(1 + n_disc + n_ann);
    radii.push(0.0);
    for k in 1..=n_disc {
        let t = k as f64 / n_disc as f64;
        radii.push(a_disc * (0.5 * PI * t).sin());
    }
    for k in 1..=n_ann {
        let t = k as f64 / n_ann as f64;
        radii.push(a_disc + (r_far - a_disc) * t.powf(2.2));
    }
    let n_rad = radii.len() - 1;
    let mut pts = Vec::with_capacity(2 * (1 + n_rad * (nt + 1)));
    pts.push(0.0);
    pts.push(0.0);
    let (a0, a1) = (-0.5 * PI, 0.0_f64);
    for j in 0..=nt {
        let phi = a0 + (a1 - a0) * (j as f64 / nt as f64);
        let (cp, sp) = (phi.cos(), phi.sin());
        for &rho in radii.iter().skip(1) {
            let r = (rho * cp).max(0.0);
            let z = rho * sp;
            pts.push(r);
            pts.push(z);
        }
    }
    let vid = |i: usize, j: usize| -> u32 {
        if i == 0 {
            0
        } else {
            (1 + j * n_rad + (i - 1)) as u32
        }
    };
    let mut cells = Vec::new();
    let mut cell_labels = Vec::new();
    for j in 0..nt {
        cells.extend_from_slice(&[0, vid(1, j), vid(1, j + 1)]);
        cell_labels.push(1);
        for i in 1..n_rad {
            let (v00, v10, v11, v01) = (vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1));
            cells.extend_from_slice(&[v00, v10, v11]);
            cell_labels.push(1);
            cells.extend_from_slice(&[v00, v11, v01]);
            cell_labels.push(1);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for j in 0..nt {
        facets.extend_from_slice(&[vid(n_rad, j), vid(n_rad, j + 1)]);
        facet_labels.push(4);
    }
    for i in 0..n_rad {
        facets.extend_from_slice(&[vid(i, 0), vid(i + 1, 0)]);
        facet_labels.push(3);
        facets.extend_from_slice(&[vid(i, nt), vid(i + 1, nt)]);
        facet_labels.push(if i < n_disc { 1 } else { 2 });
    }
    let mut mesh = SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels);
    if curved {
        let mut nodes = Vec::new();
        for j in 0..nt {
            let pm = a0 + (a1 - a0) * ((j as f64 + 0.5) / nt as f64);
            let (cp, sp) = (pm.cos(), pm.sin());
            for (i, &rho) in radii.iter().enumerate().skip(1) {
                nodes.push(([vid(i, j), vid(i, j + 1)], [(rho * cp).max(0.0), rho * sp, 0.0]));
            }
        }
        mesh.set_edge_nodes(&nodes);
    }
    (mesh, radii)
}

/// Builds a solid 2D circular disk `r in [0, R]` with optional curved boundary & ring arcs (`curved = true`).
/// Exterior boundary is labeled `1`.
fn solid_disk_tri(r_max: f64, nr: usize, nt: usize, curved: bool) -> Discretisation {
    let mut pts = Vec::with_capacity(2 * (1 + nr * nt));
    pts.push(0.0);
    pts.push(0.0);
    for j in 0..nt {
        let a = 2.0 * PI * (j as f64 / nt as f64);
        let (ca, sa) = (a.cos(), a.sin());
        for i in 1..=nr {
            let r = r_max * (i as f64 / nr as f64);
            pts.push(r * ca);
            pts.push(r * sa);
        }
    }
    let vid = |i: usize, j: usize| -> u32 {
        if i == 0 {
            0
        } else {
            (1 + (j % nt) * nr + (i - 1)) as u32
        }
    };
    let mut cells = Vec::new();
    let mut cell_labels = Vec::new();
    for j in 0..nt {
        let j1 = (j + 1) % nt;
        cells.extend_from_slice(&[0, vid(1, j), vid(1, j1)]);
        cell_labels.push(1);
        for i in 1..nr {
            let (v00, v10, v11, v01) = (vid(i, j), vid(i + 1, j), vid(i + 1, j1), vid(i, j1));
            cells.extend_from_slice(&[v00, v10, v11]);
            cell_labels.push(1);
            cells.extend_from_slice(&[v00, v11, v01]);
            cell_labels.push(1);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for j in 0..nt {
        let j1 = (j + 1) % nt;
        facets.extend_from_slice(&[vid(nr, j), vid(nr, j1)]);
        facet_labels.push(1);
    }
    let mut mesh = SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels);
    if curved {
        let mut nodes = Vec::new();
        for j in 0..nt {
            let j1 = (j + 1) % nt;
            let am = 2.0 * PI * ((j as f64 + 0.5) / nt as f64);
            let (ca, sa) = (am.cos(), am.sin());
            for i in 1..=nr {
                let r = r_max * (i as f64 / nr as f64);
                nodes.push(([vid(i, j), vid(i, j1)], [r * ca, r * sa, 0.0]));
            }
        }
        mesh.set_edge_nodes(&nodes);
    }
    mesh
}

fn modified_bessel_i0(x: f64) -> f64 {
    let half = 0.5 * x;
    let sq = half * half;
    let mut term = 1.0;
    let mut sum = 1.0;
    for k in 1..=25 {
        term *= sq / ((k * k) as f64);
        sum += term;
        if term < 1e-16 * sum {
            break;
        }
    }
    sum
}

#[test]
fn g2a3_axisymmetric_electrostatic_coax_capacitance_matches_closed_form() {
    let (a, b, len, eps_r): (f64, f64, f64, f64) = (1.0e-3, 4.0e-3, 2.0e-3, 3.5);
    let c_exact = 2.0 * PI * EPS0 * eps_r * len / (b / a).ln();

    // 1. P2 triangular meridian mesh via direct solver (Terminal + Ground => tests G2a-3 + G2a-4 together)
    let tri = rect_rz_tri(a, b, 0.0, len, 20, 4);
    let mut p = Problem::new(Study::AxisymmetricElectrostatic, 2);
    p.materials.default.insert("eps_r".into(), eps_r);
    p.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Terminal("inner".into()) },
        Bc { labels: vec![2], kind: BcKind::Ground },
    ];
    let res = solve_electrostatics(&tri, &p).unwrap();
    assert_eq!(res.study, "axisymmetric_electrostatic");
    assert_eq!(res.dim, 2);

    let c_num = res.scalar("capacitance").unwrap();
    let rel_err = (c_num - c_exact).abs() / c_exact;
    assert!(rel_err < 1e-5, "P2 coax C_num={c_num:.6e} vs C_exact={c_exact:.6e} (err={rel_err:.2e})");

    let q_inner = res.scalar("Q inner (C)").unwrap();
    let q_tot = res.scalar("Q total (C)").unwrap();
    assert!((q_inner - c_num).abs() / c_exact < 1e-11, "Q inner={q_inner:.6e} vs C={c_num:.6e}");
    assert!((q_tot - c_num).abs() / c_exact < 1e-11, "Q total={q_tot:.6e} vs C={c_num:.6e}");

    let v_vals = &res.solutions[0].field("V").unwrap().values;
    let coords = tri.dof_coordinates(2);
    let mut max_v_err = 0.0_f64;
    for i in 0..v_vals.len() {
        let r = coords[2 * i];
        let v_exact = (b / r).ln() / (b / a).ln();
        max_v_err = max_v_err.max((v_vals[i] - v_exact).abs());
    }
    assert!(max_v_err < 1e-4, "coax radial potential max_err={max_v_err:.2e}");

    // 2. Q2 quadrilateral meridian mesh via Physics::solve envelope
    let quad = rect_rz_quad(a, b, 0.0, len, 14, 2);
    let resolver = MapResolver::new(&[("diel", vec![1])], &[("inner", vec![1]), ("outer", vec![2])]);
    let mut spec = ProblemSpec::new("dfs", 2, "axisymmetric_electrostatic");
    spec.materials.insert("diel".into(), MaterialAssign::Props([("eps_r".into(), eps_r)].into()));
    spec.bcs.push(BcSpec { on: "inner".into(), kind: "potential".into(), params: json!({ "value": 2.5 }) });
    spec.bcs.push(BcSpec { on: "outer".into(), kind: "ground".into(), params: serde_json::Value::Null });
    let mut ctx = Ctx::new(&resolver);
    let r_quad = Dfs.solve(&quad, &spec, &mut ctx).unwrap();
    let c_quad = r_quad.scalar("capacitance").unwrap();
    assert!((c_quad - c_exact).abs() / c_exact < 1e-5, "Q2 quad coax C={c_quad:.6e} vs {c_exact:.6e}");
}

#[test]
fn g2a3_axisymmetric_conduction_and_nonnegative_r_validation() {
    let (a, b, len, sigma, v0): (f64, f64, f64, f64, f64) = (1.0e-3, 3.0e-3, 2.0e-3, 5.0, 2.0);
    let p_exact = (2.0 * PI * sigma * len / (b / a).ln()) * v0 * v0;

    let tri = rect_rz_tri(a, b, 0.0, len, 20, 4);
    let resolver = MapResolver::new(&[("cond", vec![1])], &[("in", vec![1]), ("out", vec![2])]);
    let mut spec = ProblemSpec::new("dfs", 2, "axisymmetric_conduction");
    spec.materials.insert("cond".into(), MaterialAssign::Props([("sigma".into(), sigma)].into()));
    spec.bcs.push(BcSpec { on: "in".into(), kind: "voltage".into(), params: json!({ "value": v0 }) });
    spec.bcs.push(BcSpec { on: "out".into(), kind: "ground".into(), params: serde_json::Value::Null });
    let mut ctx = Ctx::new(&resolver);
    let res = Dfs.solve(&Mesh::from_solver_mesh(&tri).unwrap(), &spec, &mut ctx).unwrap();
    assert_eq!(res.study, "axisymmetric_conduction");
    let p_num = res.scalar("P_joule (W)").unwrap();
    assert!((p_num - p_exact).abs() / p_exact < 1e-5, "axisymmetric P_joule={p_num:.6e} vs exact={p_exact:.6e}");

    // Negative radial coordinates (< -1e-12) must be rejected across all axisymmetric studies
    let bad = rect_rz_tri(-0.01, 1.0, 0.0, 1.0, 4, 2);
    for study in [Study::AxisymmetricElectrostatic, Study::AxisymmetricConduction, Study::AxisymmetricHeatStationary] {
        let mut p = Problem::new(study.clone(), 2);
        p.materials.default.insert("eps_r".into(), 1.0);
        p.materials.default.insert("sigma".into(), 1.0);
        p.materials.default.insert("k".into(), 1.0);
        p.bcs = vec![Bc { labels: vec![2], kind: BcKind::Ground }];
        if matches!(study, Study::AxisymmetricHeatStationary) {
            p.bcs = vec![Bc { labels: vec![2], kind: BcKind::Temperature(300.0) }];
        }
        let err = match study {
            Study::AxisymmetricElectrostatic => solve_electrostatics(&bad, &p).unwrap_err(),
            Study::AxisymmetricConduction => solve_conduction(&bad, &p).unwrap_err(),
            Study::AxisymmetricHeatStationary => solve_heat(&bad, &p).unwrap_err(),
            _ => unreachable!(),
        };
        assert!(err.contains("r = x[0] >= -1e-12"), "unexpected error: {err}");
    }

    // Tiny roundoff noise r = -1e-13 must still succeed cleanly
    let eps_neg = rect_rz_tri(-1.0e-13, 1.0e-3, 0.0, 1.0e-3, 6, 2);
    let mut p_ok = Problem::new(Study::AxisymmetricHeatStationary, 1);
    p_ok.materials.default.insert("k".into(), 2.0);
    p_ok.bcs = vec![Bc { labels: vec![2], kind: BcKind::Temperature(300.0) }];
    assert!(solve_heat(&eps_neg, &p_ok).is_ok());
}

#[test]
fn g2a3_axisymmetric_heat_spreading_halfspace_isothermal_and_isoflux_disc() {
    let (a, r_far, k, t_inf) = (1.0e-3, 25.0e-3, 10.0, 300.0);
    let (n_disc, n_ann, nt) = (16, 24, 16);
    let (mesh, radii) = spreading_halfspace_tri(a, r_far, n_disc, n_ann, nt, true);
    let gl4 = gauss_legendre_1d(4);

    // Helper: evaluate quadratic Lagrange P2 along 1D edge [t0, t_mid, t1]
    let eval_p2_1d = |s: f64, y0: f64, ym: f64, y1: f64| -> f64 {
        let l0 = s * (s - 1.0) * 0.5;
        let lm = 1.0 - s * s;
        let l1 = s * (s + 1.0) * 0.5;
        l0 * y0 + lm * ym + l1 * y1
    };

    // 1. Isoflux disc: q0 = 1e5 W/m^2 on r in [0, a], R_exact = 8 / (3 * pi^2 * k * a)
    let q0 = 1.0e5;
    let mut p_flux = Problem::new(Study::AxisymmetricHeatStationary, 2);
    p_flux.materials.default.insert("k".into(), k);
    p_flux.farfield_t_inf = t_inf;
    p_flux.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Flux(q0) },
        Bc { labels: vec![4], kind: BcKind::FarField { order: 1, decay_power: 1.0, center: Some([0.0, 0.0, 0.0]) } },
    ];
    let r_flux = solve_heat(&mesh, &p_flux).unwrap();
    let t_flux = &r_flux.solutions[0].field("T").unwrap().values;
    let q_total_expected = q0 * PI * a * a;
    assert!(
        (r_flux.scalar("P_in (W)").unwrap() - q_total_expected).abs() / q_total_expected < 1e-11,
        "P_in={:.6e} vs {q_total_expected:.6e}",
        r_flux.scalar("P_in (W)").unwrap()
    );

    let nv = mesh.n_points();
    let mut t_disc_int = 0.0;
    for f in 0..mesh.n_facets() {
        if mesh.facet_labels[f] == 1 {
            let fv = mesh.facet(f);
            let eid = mesh.edge_index(fv[0], fv[1]);
            let r0 = mesh.point(fv[0] as usize)[0];
            let r1 = mesh.point(fv[1] as usize)[0];
            let (y0, y1, ym) = (t_flux[fv[0] as usize], t_flux[fv[1] as usize], t_flux[nv + eid]);
            let half_dr = 0.5 * (r1 - r0).abs();
            for &(s, w) in &gl4 {
                let rq = 0.5 * ((1.0 - s) * r0 + (1.0 + s) * r1);
                let tq = eval_p2_1d(s, y0, ym, y1);
                t_disc_int += w * half_dr * 2.0 * PI * rq * tq;
            }
        }
    }
    let t_bar_disc = t_disc_int / (PI * a * a);
    let r_isoflux_num = (t_bar_disc - t_inf) / q_total_expected;
    let r_isoflux_exact = 8.0 / (3.0 * PI * PI * k * a);
    let err_isoflux = (r_isoflux_num - r_isoflux_exact).abs() / r_isoflux_exact;
    assert!(
        err_isoflux < 0.01,
        "isoflux spreading resistance R_num={r_isoflux_num:.4} vs R_exact={r_isoflux_exact:.4} (err={:.2}%)",
        err_isoflux * 100.0
    );

    // 2. Isothermal disc: T = T_inf + dT on r in [0, a], R_exact = 1 / (4 * k * a)
    let dt = 10.0;
    let mut p_iso = Problem::new(Study::AxisymmetricHeatStationary, 2);
    p_iso.materials.default.insert("k".into(), k);
    p_iso.farfield_t_inf = t_inf;
    p_iso.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Temperature(t_inf + dt) },
        Bc { labels: vec![4], kind: BcKind::FarField { order: 1, decay_power: 1.0, center: Some([0.0, 0.0, 0.0]) } },
    ];
    let r_iso = solve_heat(&mesh, &p_iso).unwrap();
    let t_iso = &r_iso.solutions[0].field("T").unwrap().values;
    // By weak-form energy conservation, heat leaving the far-field Robin hemisphere equals disc input Q_in.
    let mut q_out_far = 0.0;
    let r_outer = *radii.last().unwrap();
    for f in 0..mesh.n_facets() {
        if mesh.facet_labels[f] == 4 {
            let fv = mesh.facet(f);
            let eid = mesh.edge_index(fv[0], fv[1]);
            let p0 = mesh.point(fv[0] as usize);
            let p1 = mesh.point(fv[1] as usize);
            let pm = mesh.edge_node(eid).unwrap();
            let (y0, y1, ym) = (t_iso[fv[0] as usize], t_iso[fv[1] as usize], t_iso[nv + eid]);
            for &(s, w) in &gl4 {
                let l0 = s * (s - 1.0) * 0.5;
                let lm = 1.0 - s * s;
                let l1 = s * (s + 1.0) * 0.5;
                let d0 = s - 0.5;
                let dm = -2.0 * s;
                let d1 = s + 0.5;
                let rq = (l0 * p0[0] + lm * pm[0] + l1 * p1[0]).max(0.0);
                let dr = d0 * p0[0] + dm * pm[0] + d1 * p1[0];
                let dz = d0 * p0[1] + dm * pm[1] + d1 * p1[1];
                let ds = dr.hypot(dz);
                let tq = eval_p2_1d(s, y0, ym, y1);
                q_out_far += w * ds * 2.0 * PI * rq * (k / r_outer) * (tq - t_inf);
            }
        }
    }
    let r_isoth_num = dt / q_out_far;
    let r_isoth_exact = 1.0 / (4.0 * k * a);
    let err_isoth = (r_isoth_num - r_isoth_exact).abs() / r_isoth_exact;
    assert!(
        err_isoth < 0.015,
        "isothermal spreading resistance R_num={r_isoth_num:.4} vs R_exact={r_isoth_exact:.4} (err={:.2}%)",
        err_isoth * 100.0
    );
    assert!(r_isoflux_num > r_isoth_num);
}

#[test]
fn g2a4_heat_pin_energy_balance_and_electro_terminal_charges() {
    // 1. Planar 2D heat_stationary with two flux faces (inflow + outflow) and convection sink
    let (w, h, k, q_in, h_conv, t_ext) = (1.0, 0.5, 4.0, 200.0, 10.0, 300.0);
    let mesh = rect_rz_tri(0.0, w, 0.0, h, 8, 4);
    let mut p = Problem::new(Study::HeatStationary, 2);
    p.materials.default.insert("k".into(), k);
    p.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Flux(q_in) },
        Bc { labels: vec![2], kind: BcKind::Convection { h: h_conv, text: t_ext } },
    ];
    let res = solve_heat(&mesh, &p).unwrap();
    let p_expected = q_in * h;
    assert!((res.scalar("P_in 1 (W)").unwrap() - p_expected).abs() < 1e-10);
    assert!((res.scalar("P_in (W)").unwrap() - p_expected).abs() < 1e-10);
    // Exact 1D profile: q_in = h_conv * (T_right - t_ext) => T_right = t_ext + q_in / h_conv
    let t_max = res.scalar("T max (K)").unwrap();
    let t_min = res.scalar("T min (K)").unwrap();
    assert!((t_min - (t_ext + q_in / h_conv)).abs() < 1e-9);
    assert!((t_max - (t_ext + q_in * (1.0 / h_conv + w / k))).abs() < 1e-9);

    // Two flux BCs (positive & negative) + Dirichlet temperature: net P_in is algebraic sum
    let mut p2 = Problem::new(Study::HeatStationary, 2);
    p2.materials.default.insert("k".into(), k);
    p2.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Flux(q_in) },
        Bc { labels: vec![3], kind: BcKind::Flux(-40.0) },
        Bc { labels: vec![2], kind: BcKind::Temperature(300.0) },
    ];
    let res2 = solve_heat(&mesh, &p2).unwrap();
    let p1 = q_in * h;
    let p3 = -40.0 * w;
    assert!((res2.scalar("P_in 1 (W)").unwrap() - p1).abs() < 1e-10);
    assert!((res2.scalar("P_in 3 (W)").unwrap() - p3).abs() < 1e-10);
    assert!((res2.scalar("P_in (W)").unwrap() - (p1 + p3)).abs() < 1e-10);

    // 2. Axisymmetric heat_stationary flux conservation: Flux at r=a, Convection at r=b
    let (a, b, len, q_r) = (0.01, 0.02, 0.03, 500.0);
    let ax = rect_rz_tri(a, b, 0.0, len, 12, 3);
    let mut pa = Problem::new(Study::AxisymmetricHeatStationary, 2);
    pa.materials.default.insert("k".into(), 20.0);
    pa.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Flux(q_r) },
        Bc { labels: vec![2], kind: BcKind::Convection { h: 25.0, text: 300.0 } },
    ];
    let ra = solve_heat(&ax, &pa).unwrap();
    let p_ax_expected = q_r * 2.0 * PI * a * len;
    assert!((ra.scalar("P_in 1 (W)").unwrap() - p_ax_expected).abs() / p_ax_expected < 1e-11);
    assert!((ra.scalar("P_in (W)").unwrap() - p_ax_expected).abs() / p_ax_expected < 1e-11);

    // 3. Electrostatics multi-terminal charge conservation + nonzero rho_v Gauss's law check
    let mut pe = Problem::new(Study::Electrostatic, 2);
    pe.materials.default.insert("eps_r".into(), 2.0);
    pe.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Terminal("left".into()) },
        Bc { labels: vec![2], kind: BcKind::Terminal("right".into()) },
    ];
    let re = solve_electrostatics(&mesh, &pe).unwrap();
    let cap = CapacitanceMatrixData::of(&re).unwrap();
    let q_left = re.scalar("Q left (C)").unwrap();
    let q_right = re.scalar("Q right (C)").unwrap();
    let q_tot = re.scalar("Q total (C)").unwrap();
    assert!((q_left - cap.maxwell_matrix_f[0][0]).abs() < 1e-18);
    assert!((q_right - cap.maxwell_matrix_f[1][0]).abs() < 1e-18);
    assert!((q_tot).abs() < 1e-12 * q_left.abs(), "closed two-terminal Q_total must vanish, got {q_tot:.3e}");

    // With uniform volume charge density rho_v on axisymmetric coax (1 V on left, 0 V on right): Q_a + Q_b = -rho_v * Vol
    let rho_v = 1.0e-4;
    let mut pa_rho = Problem::new(Study::AxisymmetricElectrostatic, 2);
    pa_rho.materials.default.insert("eps_r".into(), 2.0);
    pa_rho.materials.default.insert("rho_v".into(), rho_v);
    pa_rho.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Terminal("inner".into()) },
        Bc { labels: vec![2], kind: BcKind::Terminal("outer".into()) },
    ];
    let ra_rho = solve_electrostatics(&ax, &pa_rho).unwrap();
    let vol = PI * (b * b - a * a) * len;
    let q_in_r = ra_rho.scalar("Q inner (C)").unwrap();
    let q_out_r = ra_rho.scalar("Q outer (C)").unwrap();
    let q_tot_r = ra_rho.scalar("Q total (C)").unwrap();
    assert!((q_in_r + q_out_r - q_tot_r).abs() < 1e-22);
    assert!(
        (q_tot_r + rho_v * vol).abs() / (rho_v * vol) < 1e-10,
        "Gauss law: Q_in+Q_out={q_tot_r:.6e} vs -rho*V={:.6e}",
        -rho_v * vol
    );
}

#[test]
fn o71_pennes_bioheat_stationary_axisymmetric_transient_and_validation() {
    // 1. 1D analytical Pennes cosh solution in heat_stationary via ProblemSpec (envelope + per-domain + study params)
    let (len, h_box, k, w_b, t_blood, t0): (f64, f64, f64, f64, f64, f64) = (0.04, 0.01, 0.5, 2000.0, 310.15, 316.15);
    let m_slab = rect_rz_tri(0.0, len, 0.0, h_box, 32, 2);
    let m_param = (w_b / k).sqrt();

    let resolver = MapResolver::new(&[("tissue", vec![1])], &[("left", vec![1])]);
    let mut spec = ProblemSpec::new("dfs", 2, "heat_stationary");
    spec.study.params = json!({ "t_blood": t_blood });
    spec.materials.insert("tissue".into(), MaterialAssign::Props([("k".into(), k), ("perfusion".into(), w_b)].into()));
    spec.bcs.push(BcSpec { on: "left".into(), kind: "temperature".into(), params: json!({ "value": t0 }) });
    let mut ctx = Ctx::new(&resolver);
    let r_env = Dfs.solve(&Mesh::from_solver_mesh(&m_slab).unwrap(), &spec, &mut ctx).unwrap();
    let t_vals = &r_env.solutions[0].field("T").unwrap().values;
    let coords = m_slab.dof_coordinates(2);
    let mut max_err = 0.0_f64;
    for i in 0..t_vals.len() {
        let x = coords[2 * i];
        let t_exact = t_blood + (t0 - t_blood) * (m_param * (len - x)).cosh() / (m_param * len).cosh();
        max_err = max_err.max((t_vals[i] - t_exact).abs());
    }
    assert!(max_err < 5e-5, "1D Pennes cosh max_err={max_err:.3e}");

    // 2. Axisymmetric cylindrical radial Pennes with metabolic heat Q_m and Bessel I_0 solution
    let (r_cyl, z_cyl, q_m, t_wall) = (0.02, 0.01, 1500.0, 305.15);
    let m_cyl = rect_rz_tri(0.0, r_cyl, 0.0, z_cyl, 28, 2);
    let mut p_cyl = Problem::new(Study::AxisymmetricHeatStationary, 2);
    p_cyl.materials.default.insert("k".into(), k);
    p_cyl.materials.default.insert("Q".into(), q_m);
    p_cyl.materials.default.insert("w_b".into(), w_b);
    p_cyl.materials.default.insert("t_blood".into(), t_blood);
    p_cyl.bcs = vec![Bc { labels: vec![2], kind: BcKind::Temperature(t_wall) }];
    let r_cyl_res = solve_heat(&m_cyl, &p_cyl).unwrap();
    let tc = &r_cyl_res.solutions[0].field("T").unwrap().values;
    let c_cyl = m_cyl.dof_coordinates(2);
    let t_inf_bio = t_blood + q_m / w_b;
    let i0_max = modified_bessel_i0(m_param * r_cyl);
    let mut cyl_err = 0.0_f64;
    for i in 0..tc.len() {
        let r = c_cyl[2 * i];
        let t_exact = t_inf_bio + (t_wall - t_inf_bio) * modified_bessel_i0(m_param * r) / i0_max;
        cyl_err = cyl_err.max((tc[i] - t_exact).abs());
    }
    assert!(cyl_err < 2e-5, "Axisymmetric Pennes Bessel I0 max_err={cyl_err:.3e}");

    // 3. All-insulated body with w_b > 0 must solve uniquely (not singular Neumann!)
    for (study, m_ref) in [(Study::HeatStationary, &m_slab), (Study::AxisymmetricHeatStationary, &m_cyl)] {
        let mut p_ins = Problem::new(study, 2);
        p_ins.materials.default.insert("k".into(), k);
        p_ins.materials.default.insert("Q".into(), q_m);
        p_ins.materials.default.insert("w_b".into(), w_b);
        p_ins.t_blood = t_blood;
        let r_ins = solve_heat(m_ref, &p_ins).unwrap();
        let t_ins = &r_ins.solutions[0].field("T").unwrap().values;
        for &val in t_ins {
            assert!((val - t_inf_bio).abs() < 1e-9, "insulated bioheat eq T={val} vs {t_inf_bio}");
        }
    }

    // 4. Transient Pennes exponential relaxation in both fixed & adaptive steppers
    let (rho, cp, t_init, t_end) = (1050.0, 3600.0, 315.15, 1000.0);
    for stepper in ["fixed", "adaptive"] {
        let mut p_tr = Problem::new(Study::HeatTransient { t_end, n_out: 5, t0: format!("{t_init}") }, 2)
            .with_time_stepper(stepper);
        p_tr.materials.default.insert("k".into(), k);
        p_tr.materials.default.insert("rho".into(), rho);
        p_tr.materials.default.insert("Cp".into(), cp);
        p_tr.materials.default.insert("Q".into(), q_m);
        p_tr.materials.default.insert("w_b".into(), w_b);
        p_tr.t_blood = t_blood;
        let r_tr = solve_heat(&m_slab, &p_tr).unwrap();
        assert_eq!(r_tr.solutions.len(), 6);
        let tau = (rho * cp) / w_b;
        for (j, sol) in r_tr.solutions.iter().enumerate() {
            let t_sec = t_end * (j as f64 / 5.0);
            let exact = t_inf_bio + (t_init - t_inf_bio) * (-t_sec / tau).exp();
            let got = sol.field("T").unwrap().values[0];
            assert!((got - exact).abs() < 1e-4, "stepper={stepper} t={t_sec}: got={got} vs exact={exact}");
        }
    }

    // 5. Negative w_b must be rejected cleanly
    let mut p_neg = Problem::new(Study::HeatStationary, 2);
    p_neg.materials.default.insert("k".into(), 1.0);
    p_neg.materials.default.insert("w_b".into(), -1.0);
    p_neg.bcs = vec![Bc { labels: vec![1], kind: BcKind::Temperature(300.0) }];
    assert!(solve_heat(&m_slab, &p_neg).unwrap_err().contains(">= 0"));
}

#[test]
fn g1_2_g2a2_curved_tri6_electro_heat_conduction_and_axisym_sphere() {
    // 1. Planar 2D coarse quarter-annulus coax: curved Tri6 vs straight Tri6
    let (r_in, r_out, eps_r, sigma) = (1.0e-3, 3.0e-3, 2.5, 4.0);
    let m_curv = circular_annulus_tri(r_in, r_out, 0.0, 0.5 * PI, 3, 6, true);
    let m_flat = circular_annulus_tri(r_in, r_out, 0.0, 0.5 * PI, 3, 6, false);

    // 1a. Electrostatics capacitance accuracy (exact pi/2 sector)
    let c_exact = 0.5 * PI * EPS0 * eps_r / (r_out / r_in).ln();
    let mut p_el = Problem::new(Study::Electrostatic, 2);
    p_el.materials.default.insert("eps_r".into(), eps_r);
    p_el.bcs = vec![Bc { labels: vec![1], kind: BcKind::Potential(1.0) }, Bc { labels: vec![2], kind: BcKind::Ground }];
    let err_curv =
        (solve_electrostatics(&m_curv, &p_el).unwrap().scalar("capacitance").unwrap() - c_exact).abs() / c_exact;
    let err_flat =
        (solve_electrostatics(&m_flat, &p_el).unwrap().scalar("capacitance").unwrap() - c_exact).abs() / c_exact;
    assert!(err_curv < 5e-4, "2D curved Tri6 coax C rel_err={err_curv:.3e}");
    assert!(
        err_curv < err_flat * 0.2,
        "2D curved Tri6 ({err_curv:.3e}) must strongly outperform straight chords ({err_flat:.3e})"
    );

    // 1b. Conduction on curved Tri6 (must NOT reject with R32!) via both direct API and Physics::solve
    let p_exact_cond = 0.5 * PI * sigma / (r_out / r_in).ln();
    let mut p_cond = Problem::new(Study::Conduction, 2);
    p_cond.materials.default.insert("sigma".into(), sigma);
    p_cond.bcs = vec![Bc { labels: vec![1], kind: BcKind::Voltage(1.0) }, Bc { labels: vec![2], kind: BcKind::Ground }];
    let r_cond = solve_conduction(&m_curv, &p_cond).unwrap();
    let p_curv_cond = r_cond.scalar("P_joule (W)").unwrap();
    assert!((p_curv_cond - p_exact_cond).abs() / p_exact_cond < 5e-4, "curved P_joule={p_curv_cond} vs {p_exact_cond}");

    let resolver = MapResolver::new(&[("ring", vec![1])], &[("in", vec![1]), ("out", vec![2])]);
    let mut spec_cond = ProblemSpec::new("dfs", 2, "conduction");
    spec_cond.materials.insert("ring".into(), MaterialAssign::Props([("sigma".into(), sigma)].into()));
    spec_cond.bcs.push(BcSpec { on: "in".into(), kind: "voltage".into(), params: json!({ "value": 1.0 }) });
    spec_cond.bcs.push(BcSpec { on: "out".into(), kind: "ground".into(), params: serde_json::Value::Null });
    let mut ctx = Ctx::new(&resolver);
    let r_cond_env = Dfs.solve(&Mesh::from_solver_mesh(&m_curv).unwrap(), &spec_cond, &mut ctx).unwrap();
    assert!((r_cond_env.scalar("P_joule (W)").unwrap() - p_curv_cond).abs() < 1e-12);

    // 1c. Heat stationary & transient on curved Tri6 disk with exact radial parabolic solution
    let (r_disk, k_disk, q_disk, t_edge) = (2.0e-3, 2.0, 4.0e6, 300.0);
    let disk = solid_disk_tri(r_disk, 4, 24, true);
    let mut p_heat = Problem::new(Study::HeatStationary, 2);
    p_heat.materials.default.insert("k".into(), k_disk);
    p_heat.materials.default.insert("Q".into(), q_disk);
    p_heat.bcs = vec![Bc { labels: vec![1], kind: BcKind::Temperature(t_edge) }];
    let r_disk_stat = solve_heat(&disk, &p_heat).unwrap();
    let t_disk = &r_disk_stat.solutions[0].field("T").unwrap().values;
    let t_center_exact = t_edge + q_disk * r_disk * r_disk / (4.0 * k_disk);
    assert!(
        (t_disk[0] - t_center_exact).abs() < 5e-4,
        "curved Tri6 disk T_center={} vs exact={t_center_exact}",
        t_disk[0]
    );

    let mut spec_ht = ProblemSpec::new("dfs", 2, "heat_transient");
    spec_ht.study.params = json!({ "t_end": 1.0, "n_out": 2, "t0": "310.0" });
    spec_ht.materials.insert(
        "disk".into(),
        MaterialAssign::Props([("k".into(), k_disk), ("rho".into(), 1000.0), ("Cp".into(), 500.0)].into()),
    );
    spec_ht.bcs.push(BcSpec { on: "rim".into(), kind: "temperature".into(), params: json!({ "value": 300.0 }) });
    let r_disk_res = MapResolver::new(&[("disk", vec![1])], &[("rim", vec![1])]);
    let mut ctx_d = Ctx::new(&r_disk_res);
    let r_ht = Dfs.solve(&Mesh::from_solver_mesh(&disk).unwrap(), &spec_ht, &mut ctx_d).unwrap();
    assert_eq!(r_ht.solutions.len(), 3);
    assert!(r_ht.scalar("T max (K)").unwrap() <= 310.0001 && r_ht.scalar("T min (K)").unwrap() >= 299.9999);

    // 2. Axisymmetric curved Tri6 spherical shell capacitor: C = 4 * pi * eps0 * eps_r * r1 * r2 / (r2 - r1)
    let sph_curv = circular_annulus_tri(r_in, r_out, -0.5 * PI, 0.5 * PI, 6, 14, true);
    let sph_flat = circular_annulus_tri(r_in, r_out, -0.5 * PI, 0.5 * PI, 6, 14, false);
    let c_sph_exact = 4.0 * PI * EPS0 * eps_r * r_in * r_out / (r_out - r_in);
    let mut p_sph = Problem::new(Study::AxisymmetricElectrostatic, 2);
    p_sph.materials.default.insert("eps_r".into(), eps_r);
    p_sph.bcs =
        vec![Bc { labels: vec![1], kind: BcKind::Potential(1.0) }, Bc { labels: vec![2], kind: BcKind::Ground }];
    let c_sph_num = solve_electrostatics(&sph_curv, &p_sph).unwrap().scalar("capacitance").unwrap();
    let c_sph_flat = solve_electrostatics(&sph_flat, &p_sph).unwrap().scalar("capacitance").unwrap();
    let sph_err = (c_sph_num - c_sph_exact).abs() / c_sph_exact;
    let sph_flat_err = (c_sph_flat - c_sph_exact).abs() / c_sph_exact;
    assert!(sph_err < 2e-4, "axisym curved spherical C_num={c_sph_num:.6e} vs {c_sph_exact:.6e} (err={sph_err:.2e})");
    assert!(
        sph_err < sph_flat_err * 0.25,
        "curved Tri6 should beat flat Tri6 on axisymmetric spherical cap: curv={sph_err:.2e} flat={sph_flat_err:.2e}"
    );
}

#[test]
fn fr_s1_1_o2_3_2d_interior_same_domain_sheet_and_quarter_point() {
    // 2D rectangle [-W/2, W/2] x [-H/2, H/2] with interior zero-thickness conductor strip on z = 0, x in [-w/2, w/2]
    let (w_box, h_box, w_sheet) = (10.0e-3, 8.0e-3, 4.0e-3);
    let (nx, ny) = (20, 16); // x in -5..5 (dx=0.5mm -> x=-2,2 hit grid nodes 6 and 14), z=0 hits j=8
    let mut pts = Vec::with_capacity((nx + 1) * (ny + 1) * 2);
    for j in 0..=ny {
        let z = -0.5 * h_box + h_box * (j as f64 / ny as f64);
        for i in 0..=nx {
            let x = -0.5 * w_box + w_box * (i as f64 / nx as f64);
            pts.push(x);
            pts.push(z);
        }
    }
    let vid = |i: usize, j: usize| -> u32 { (j * (nx + 1) + i) as u32 };
    let mut cells = Vec::with_capacity(nx * ny * 6);
    let mut cell_labels = Vec::with_capacity(nx * ny * 2);
    for j in 0..ny {
        for i in 0..nx {
            let (v00, v10, v11, v01) = (vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1));
            cells.extend_from_slice(&[v00, v10, v11]);
            cell_labels.push(1);
            cells.extend_from_slice(&[v00, v11, v01]);
            cell_labels.push(1);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for j in 0..ny {
        facets.extend_from_slice(&[vid(0, j), vid(0, j + 1)]);
        facet_labels.push(1);
        facets.extend_from_slice(&[vid(nx, j), vid(nx, j + 1)]);
        facet_labels.push(1);
    }
    for i in 0..nx {
        facets.extend_from_slice(&[vid(i, 0), vid(i + 1, 0)]);
        facet_labels.push(1);
        facets.extend_from_slice(&[vid(i, ny), vid(i + 1, ny)]);
        facet_labels.push(1);
    }
    // Interior same-domain sheet facets (shared by n == 2 domain-1 triangles)
    let i_start = nx / 2 - ((0.5 * w_sheet / (w_box / nx as f64)).round() as usize);
    let i_end = nx - i_start;
    let j_mid = ny / 2;
    for i in i_start..i_end {
        facets.extend_from_slice(&[vid(i, j_mid), vid(i + 1, j_mid)]);
        facet_labels.push(10);
    }

    let mesh = SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels);

    // 1. Direct enrich_quarter_point_mesh activates cleanly on the 2 sheet tips
    let mut p_qp = Problem::new(Study::Electrostatic, 2).with_singular_edges("quarter_point");
    p_qp.materials.default.insert("eps_r".into(), 1.0);
    p_qp.bcs = vec![
        Bc { labels: vec![10], kind: BcKind::Terminal("strip".into()) },
        Bc { labels: vec![1], kind: BcKind::Ground },
    ];
    let (enriched, n_tips, n_shifted) =
        enrich_quarter_point_mesh(&mesh, &p_qp).expect("2D QP enrichment must activate");
    assert_eq!(n_tips, 2);
    assert!(n_shifted > 0 && enriched.has_qp());

    let res_qp = solve_electrostatics(&mesh, &p_qp).unwrap();
    assert!(res_qp.log.iter().any(|l| l.contains("singular_edges=quarter_point")), "{:?}", res_qp.log);
    let c_qp = res_qp.scalar("C_strip_strip (F)").unwrap();
    let q_strip = res_qp.scalar("Q strip (C)").unwrap();
    assert!((q_strip - c_qp).abs() / c_qp < 1e-11);
    assert!(c_qp > 0.0);

    // 2. Also verify Physics::solve envelope with Potential & Ground on 2D interior sheet + singular_edges = "quarter_point"
    let resolver = MapResolver::new(&[("air", vec![1])], &[("strip", vec![10]), ("outer", vec![1])]);
    let mut spec = ProblemSpec::new("dfs", 2, "electrostatic");
    spec.study.params = json!({ "singular_edges": "quarter_point" });
    spec.materials.insert("air".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
    spec.bcs.push(BcSpec { on: "strip".into(), kind: "potential".into(), params: json!({ "value": 1.0 }) });
    spec.bcs.push(BcSpec { on: "outer".into(), kind: "ground".into(), params: serde_json::Value::Null });
    let mut ctx = Ctx::new(&resolver);
    let res_env = Dfs.solve(&Mesh::from_solver_mesh(&mesh).unwrap(), &spec, &mut ctx).unwrap();
    assert!((res_env.scalar("capacitance").unwrap() - c_qp).abs() / c_qp < 1e-11);
}

#[test]
fn g2a_2_curved_tet10_3d_heat_and_conduction() {
    // 3D annular cylinder r_in..r_out, height L=1, curved mid-edge nodes on curved surfaces (Tet10):
    // steady heat (k=3, T(r_in)=310, T(r_out)=300) and conduction (sigma=2e4, V(r_in)=1, V(r_out)=0)
    // must integrate smoothly and reject inverted curved mid-edges cleanly.
    let (r_in, r_out, height) = (1.0e-3, 2.0e-3, 1.0e-3);
    let (nr, nth, nz) = (4, 16, 2);
    let mut pts: Vec<f64> = Vec::new();
    let vid = |ir: usize, it: usize, iz: usize| (iz * (nr + 1) * nth + ir * nth + (it % nth)) as u32;
    for iz in 0..=nz {
        let z = height * (iz as f64) / (nz as f64);
        for ir in 0..=nr {
            let r = r_in + (r_out - r_in) * (ir as f64) / (nr as f64);
            for it in 0..nth {
                let th = 2.0 * PI * (it as f64) / (nth as f64);
                pts.extend_from_slice(&[r * th.cos(), r * th.sin(), z]);
            }
        }
    }
    let mut cells = Vec::new();
    let mut cell_labels = Vec::new();
    let mut push_tet = |a: u32, b: u32, c: u32, d: u32| {
        cells.extend_from_slice(&[a, b, c, d]);
        cell_labels.push(1);
    };
    for iz in 0..nz {
        for ir in 0..nr {
            for it in 0..nth {
                let it1 = (it + 1) % nth;
                let p = [
                    vid(ir, it, iz),
                    vid(ir + 1, it, iz),
                    vid(ir + 1, it1, iz),
                    vid(ir, it1, iz),
                    vid(ir, it, iz + 1),
                    vid(ir + 1, it, iz + 1),
                    vid(ir + 1, it1, iz + 1),
                    vid(ir, it1, iz + 1),
                ];
                // 6-tet Kuhn decomposition of the hexahedral sector
                push_tet(p[0], p[1], p[2], p[6]);
                push_tet(p[0], p[2], p[3], p[6]);
                push_tet(p[0], p[3], p[7], p[6]);
                push_tet(p[0], p[7], p[4], p[6]);
                push_tet(p[0], p[4], p[5], p[6]);
                push_tet(p[0], p[5], p[1], p[6]);
            }
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for iz in 0..nz {
        for it in 0..nth {
            let it1 = (it + 1) % nth;
            let (a0, b0, a1, b1) = (vid(0, it, iz), vid(0, it1, iz), vid(0, it, iz + 1), vid(0, it1, iz + 1));
            facets.extend_from_slice(&[a0, b0, b1]);
            facet_labels.push(1);
            facets.extend_from_slice(&[a0, b1, a1]);
            facet_labels.push(1);
            let (c0, d0, c1, d1) = (vid(nr, it, iz), vid(nr, it1, iz), vid(nr, it, iz + 1), vid(nr, it1, iz + 1));
            facets.extend_from_slice(&[c0, d0, d1]);
            facet_labels.push(2);
            facets.extend_from_slice(&[c0, d1, c1]);
            facet_labels.push(2);
        }
    }
    let mut mesh_curv =
        SimplexMesh::new(3, pts.clone(), cells.clone(), cell_labels.clone(), facets.clone(), facet_labels.clone());
    let mut edge_nodes = Vec::new();
    for iz in 0..=nz {
        let z = height * (iz as f64) / (nz as f64);
        for ir in 0..=nr {
            let r = r_in + (r_out - r_in) * (ir as f64) / (nr as f64);
            for it in 0..nth {
                let it1 = (it + 1) % nth;
                let th_mid = 2.0 * PI * ((it as f64) + 0.5) / (nth as f64);
                edge_nodes.push(([vid(ir, it, iz), vid(ir, it1, iz)], [r * th_mid.cos(), r * th_mid.sin(), z]));
            }
        }
    }
    for iz in 0..nz {
        let z_mid = height * ((iz as f64) + 0.5) / (nz as f64);
        for (ir, r) in [(0usize, r_in), (nr, r_out)] {
            for it in 0..nth {
                let it1 = (it + 1) % nth;
                let th_mid = 2.0 * PI * ((it as f64) + 0.5) / (nth as f64);
                edge_nodes.push(([vid(ir, it, iz), vid(ir, it1, iz + 1)], [r * th_mid.cos(), r * th_mid.sin(), z_mid]));
            }
        }
    }
    mesh_curv.set_edge_nodes(&edge_nodes);
    let mesh_flat = SimplexMesh::new(3, pts, cells, cell_labels, facets, facet_labels);

    // Conduction analytical power: P = 2 * pi * sigma * L / ln(r_out / r_in)
    let sigma = 2.0e4;
    let p_exact = 2.0 * PI * sigma * height / (r_out / r_in).ln();
    let mut pc = Problem::new(Study::Conduction, 2);
    pc.materials.default.insert("sigma".into(), sigma);
    pc.bcs = vec![Bc { labels: vec![1], kind: BcKind::Voltage(1.0) }, Bc { labels: vec![2], kind: BcKind::Ground }];
    let rc_curv = solve_conduction(&mesh_curv, &pc).unwrap();
    let rc_flat = solve_conduction(&mesh_flat, &pc).unwrap();
    let err_curv = (rc_curv.scalar("P_joule (W)").unwrap() - p_exact).abs() / p_exact;
    let err_flat = (rc_flat.scalar("P_joule (W)").unwrap() - p_exact).abs() / p_exact;
    assert!(err_curv < 2e-3, "curved Tet10 conduction err={err_curv:.3e}");
    assert!(err_curv < err_flat * 0.4, "curved Tet10 ({err_curv:.3e}) must beat flat ({err_flat:.3e})");

    // Heat stationary on same curved Tet10 mesh
    let mut ph = Problem::new(Study::HeatStationary, 2);
    ph.materials.default.insert("k".into(), 3.0);
    ph.bcs = vec![
        Bc { labels: vec![1], kind: BcKind::Temperature(310.0) },
        Bc { labels: vec![2], kind: BcKind::Temperature(300.0) },
    ];
    let rh = solve_heat(&mesh_curv, &ph).unwrap();
    assert!((rh.scalar("T min (K)").unwrap() - 300.0).abs() < 1e-9);
    assert!((rh.scalar("T max (K)").unwrap() - 310.0).abs() < 1e-9);

    // Inverted curved mid-edge must be rejected cleanly by validate_curved_tets_mixed.
    let mut mesh_inverted = mesh_flat;
    mesh_inverted.set_edge_nodes(&[([vid(0, 0, 0), vid(1, 0, 0)], [10.0 * r_out, 0.0, 0.0])]);
    let err_heat = solve_heat(&mesh_inverted, &ph).unwrap_err();
    assert!(
        err_heat.contains("inverted Jacobian"),
        "expected inverted curved tet rejection from solve_heat, got: {err_heat}"
    );
    let err_cond = solve_conduction(&mesh_inverted, &pc).unwrap_err();
    assert!(
        err_cond.contains("inverted Jacobian"),
        "expected inverted curved tet rejection from solve_conduction, got: {err_cond}"
    );
}
