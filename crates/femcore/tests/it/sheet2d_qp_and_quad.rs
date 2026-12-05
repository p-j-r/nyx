// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for PR 2 items:
//! - 2D zero-thickness `Op::Sheet` meshing & facet emission (`FR-S1-1` / `O2-2` / `G1-1`)
//! - 2D Barsoum quarter-point enrichment on `SimplexMesh` and `Mesh::D2` (`O2-3` / `G1-2`)
//! - Degree 6 & degree 8 triangle quadrature + 4-pt/5-pt 1D facet Gauss-Legendre (`O1-5`)

use femcore::fem::{facet_rule_degree, quad_rule};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::{Mesh, SimplexMesh};
use femcore::meshing::curve2::{
    apply_quarter_point_2d, apply_quarter_point_2d_periodic, apply_quarter_point_d2,
    scaled_jacobian_min_interior_2d, sheet_rim_vertices_2d, MIN_SCALED_JACOBIAN,
};
use femcore::meshing::request::CurvedSummary;
use femcore::meshing::{mesh_evaluated, MeshPlan};
use geom::eval::Tier;
use geom::model::{Model, RegionKind};
use geom::select::Selector;
use std::collections::{BTreeMap, HashMap};

fn facet_edge_map(mesh: &SimplexMesh) -> HashMap<[u32; 2], usize> {
    let mut cell_cnt = HashMap::new();
    for c in 0..mesh.n_cells() {
        let cv = mesh.cell(c);
        for &(i, j) in &[(0, 1), (1, 2), (2, 0)] {
            let k = [cv[i].min(cv[j]), cv[i].max(cv[j])];
            *cell_cnt.entry(k).or_insert(0) += 1;
        }
    }
    cell_cnt
}

fn facet_length(mesh: &SimplexMesh, labs: &[i32]) -> (usize, f64) {
    let mut cnt = 0usize;
    let mut len = 0.0f64;
    for f in 0..mesh.n_facets() {
        if labs.contains(&mesh.facet_labels[f]) {
            let fv = mesh.facet(f);
            let a = mesh.point(fv[0] as usize);
            let b = mesh.point(fv[1] as usize);
            cnt += 1;
            len += (a[0] - b[0]).hypot(a[1] - b[1]);
        }
    }
    (cnt, len)
}

#[test]
fn mesh_2d_interior_and_interface_sheets_preserve_two_sided_cells() {
    for plan in [MeshPlan::simple(0.35), MeshPlan::adaptive(0.35, 1.0)] {
        let mut m = Model::new_2d();
        let sub = m.rect("sub", (0.0, -1.0), (4.0, 0.0));
        let air = m.rect("air", (0.0, 0.0), (4.0, 2.0));
        let s_int = m.segment("s_int", (1.0, 1.0), (3.0, 1.0));
        m.sheet("strip_int", s_int, 0.0);
        let s_if = m.segment("s_if", (1.0, 0.0), (3.0, 0.0));
        m.sheet("strip_if", s_if, 0.0);
        m.overlay(&[("sub", sub), ("air", air)]);

        let ev = m.eval(Tier::Complex).unwrap();
        let g = mesh_evaluated(ev, &plan).unwrap();
        g.mesh.check().unwrap();
        let md = MixedDiscretisation::from_simplex_mesh(&g.mesh).unwrap();
        assert!(md.n_cells() > 0);

        let int_labs = g.labels.boundary("strip_int");
        let if_labs = g.labels.boundary("strip_if");
        let (cnt_int, len_int) = facet_length(&g.mesh, &int_labs);
        let (cnt_if, len_if) = facet_length(&g.mesh, &if_labs);
        assert!(cnt_int >= 2, "expected multiple segments on interior sheet");
        assert!(cnt_if >= 2, "expected multiple segments on interface sheet");
        assert!((len_int - 2.0).abs() < 1e-10, "len_int={len_int}");
        assert!((len_if - 2.0).abs() < 1e-10, "len_if={len_if}");

        let e_cnt = facet_edge_map(&g.mesh);
        for f in 0..g.mesh.n_facets() {
            let fv = g.mesh.facet(f);
            let k = [fv[0].min(fv[1]), fv[1].max(fv[0])];
            let adj = e_cnt[&k];
            let lab = g.mesh.facet_labels[f];
            if int_labs.contains(&lab) || if_labs.contains(&lab) {
                assert_eq!(adj, 2, "sheet facet {f} must have cells on both sides");
            }
        }
    }
}

#[test]
fn mesh_2d_curved_circular_sheet_curves_and_preserves_jacobian() {
    let mut m = Model::new_2d();
    let air = m.rect("air", (-1.5, -1.5), (1.5, 1.5));
    let ring = m.circle("ring_c", (0.0, 0.0), 0.5);
    m.sheet("ring", ring, 0.0);
    m.overlay(&[("air", air)]);

    let ev = m.eval(Tier::Complex).unwrap();
    let mut plan = MeshPlan::simple(0.2);
    plan.opts.curved = true;
    let g = mesh_evaluated(ev, &plan).unwrap();
    g.mesh.check().unwrap();

    let ring_labs = g.labels.boundary("ring");
    assert!(!ring_labs.is_empty());
    let ring_curved = g
        .mesh
        .edge_node_list()
        .into_iter()
        .filter(|([a, b], _)| {
            let k = [(*a).min(*b), (*a).max(*b)];
            (0..g.mesh.n_facets()).any(|f| {
                let fv = g.mesh.facet(f);
                ring_labs.contains(&g.mesh.facet_labels[f])
                    && [fv[0].min(fv[1]), fv[0].max(fv[1])] == k
            })
        })
        .count();
    assert!(
        ring_curved > 0,
        "curved 2D sheet must receive curved edge_nodes"
    );
    let cs = CurvedSummary::from_mesh(&g.mesh).unwrap();
    assert!(cs.min_scaled_jacobian >= MIN_SCALED_JACOBIAN);
}

#[test]
fn quarter_point_2d_shifts_open_rim_only_and_respects_dirichlet_and_curved_edges() {
    let mut m = Model::new_2d();
    let air = m.rect("air", (0.0, 0.0), (4.0, 3.0));
    // Open interior strip: both tips (1.0, 2.0) and (3.0, 2.0) are free open rims.
    let seg_free = m.segment("seg_free", (1.0, 2.0), (3.0, 2.0));
    m.sheet("free_strip", seg_free, 0.0);
    // Ground-connected strip: left tip (0.0, 1.0) touches Dirichlet left boundary, right tip (1.5, 1.0) is open.
    let seg_gnd = m.segment("seg_gnd", (0.0, 1.0), (1.5, 1.0));
    m.sheet("gnd_strip", seg_gnd, 0.0);
    m.overlay(&[("air", air)]);

    let ev = m.eval(Tier::Complex).unwrap();
    let mut g = mesh_evaluated(ev, &MeshPlan::simple(0.35)).unwrap();
    let mut sheet_labels = g.labels.boundary("free_strip");
    sheet_labels.extend(g.labels.boundary("gnd_strip"));
    let dirichlet_labels = g
        .eval
        .select_labels(&Selector::Name("air.left".into()))
        .unwrap();

    let rim = sheet_rim_vertices_2d(&g.mesh, &sheet_labels, &dirichlet_labels);
    let near = |v: usize, target: [f64; 2]| -> bool {
        let p = g.mesh.point(v);
        (p[0] - target[0]).hypot(p[1] - target[1]) < 1e-9
    };
    let find_v = |target: [f64; 2]| -> usize {
        (0..g.mesh.n_points())
            .find(|&v| near(v, target))
            .expect("vertex present")
    };
    let v_free0 = find_v([1.0, 2.0]);
    let v_free1 = find_v([3.0, 2.0]);
    let v_gnd_wall = find_v([0.0, 1.0]);
    let v_gnd_tip = find_v([1.5, 1.0]);
    assert!(rim[v_free0]);
    assert!(rim[v_free1]);
    assert!(rim[v_gnd_tip]);
    assert!(
        !rim[v_gnd_wall],
        "Dirichlet wall vertex must be excluded from rim"
    );
    assert_eq!(rim.iter().filter(|&&r| r).count(), 3);

    // Pre-seed a curved edge node on one incident edge of `v_free1` to verify existing curved
    // `edge_nodes` are respected (never overwritten) and adjacent radial edges respect sagitta guard.
    let curved_edge = g
        .mesh
        .edges()
        .iter()
        .copied()
        .map(|(a, b)| [a.min(b), a.max(b)])
        .find(|&[a, b]| (a as usize == v_free1) ^ (b as usize == v_free1))
        .unwrap();
    let pa = g.mesh.point(curved_edge[0] as usize);
    let pb = g.mesh.point(curved_edge[1] as usize);
    let curved_pos = [
        0.5 * (pa[0] + pb[0]) + 0.005 * (pb[1] - pa[1]),
        0.5 * (pa[1] + pb[1]) - 0.005 * (pb[0] - pa[0]),
        0.0,
    ];
    g.mesh.set_edge_nodes(&[(curved_edge, curved_pos)]);

    let mut mesh_d2 = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let rep = apply_quarter_point_2d(&mut g.mesh, &sheet_labels, &dirichlet_labels, 0.25);
    assert_eq!(rep.rim_vertices, 3);
    assert!(rep.shifted_edges > 0);
    assert!(rep.qp_cells > 0);
    assert!(rep.min_interior_jacobian_ratio > 0.0);
    g.mesh.check().unwrap();

    // Existing curved edge node preserved verbatim and NOT flagged as QP edge
    assert_eq!(
        g.mesh
            .edge_node_list()
            .iter()
            .find(|&&(k, _)| k == curved_edge)
            .unwrap()
            .1,
        curved_pos
    );
    assert!(!g.mesh.qp_edge_list().contains(&curved_edge));

    // Straight edges adjacent to `v_free0` (away from any curved edge) sit at exact Barsoum xi = 0.25
    let en_map: BTreeMap<[u32; 2], [f64; 3]> = g.mesh.edge_node_list().into_iter().collect();
    for &[a, b] in &g.mesh.qp_edge_list() {
        let (ua, ub) = (a as usize, b as usize);
        assert!(rim[ua] ^ rim[ub]);
        if ua == v_free0 || ub == v_free0 {
            let (p_rim, p_oth) = if ua == v_free0 {
                (g.mesh.point(ua), g.mesh.point(ub))
            } else {
                (g.mesh.point(ub), g.mesh.point(ua))
            };
            let q = en_map[&[a, b]];
            let expected = [
                0.75 * p_rim[0] + 0.25 * p_oth[0],
                0.75 * p_rim[1] + 0.25 * p_oth[1],
            ];
            assert!((q[0] - expected[0]).hypot(q[1] - expected[1]) < 1e-13);
        }
    }

    // All QP cells pass degree-8 interior positivity and CurvedSummary validates cleanly.
    for c in 0..g.mesh.n_cells() {
        if g.mesh.cell_is_qp(c) {
            assert!(scaled_jacobian_min_interior_2d(&g.mesh, c) > 0.0);
        }
    }
    let cs = CurvedSummary::from_mesh(&g.mesh).unwrap();
    assert!(cs.min_scaled_jacobian > 0.0);

    // Native Mesh::D2 counterpart produces exact parity and passes summarise_native_mesh.
    let rep_d2 = apply_quarter_point_d2(&mut mesh_d2, &sheet_labels, &dirichlet_labels, 0.25);
    assert_eq!(rep_d2.rim_vertices, rep.rim_vertices);
    assert_eq!(rep_d2.shifted_edges, rep.shifted_edges);
    assert_eq!(rep_d2.qp_cells, rep.qp_cells);
    let md_d2 = MixedDiscretisation::from_cell_mesh(match &mesh_d2 {
        Mesh::D2(cm) => cm,
        _ => unreachable!(),
    })
    .unwrap();
    assert!(md_d2.has_qp());
    assert!(md_d2.check().is_ok());
}

#[test]
fn quarter_point_2d_clamps_curved_rim_sagitta_and_syncs_periodic_twins() {
    // 1. Curved-rim sagitta guard: an edge touching a rim vertex with visible sagitta `delta`
    //    must keep its curved node untouched AND clamp radial QP neighbors upward so interior
    //    degree-8 Jacobian stays strictly positive (`4*xi - 1 > 2*delta/h_y + 0.05`).
    let pts = vec![
        0.0, 0.0, // 0: open rim tip
        1.0, 0.0, // 1: interior sheet vertex
        0.5, 0.8, // 2: bulk vertex
        -0.5, 0.7, // 3: bulk vertex
        0.0, -0.8, // 4: bulk vertex
    ];
    let cells = vec![
        0, 1, 2, //
        0, 2, 3, //
        0, 3, 4, //
        0, 4, 1, //
    ];
    let mut sm = SimplexMesh::new(2, pts, cells, vec![1; 4], vec![0, 1], vec![10]);
    // Significant outward bow (delta = 0.12) on sheet edge [0, 1] of length 1.0 -> requires xi > 0.25
    sm.set_edge_nodes(&[([0, 1], [0.5, 0.12, 0.0])]);
    let rep = apply_quarter_point_2d(&mut sm, &[10], &[], 0.25);
    assert_eq!(rep.rim_vertices, 2);
    assert!(
        rep.clamped_curved_edges > 0,
        "expected curved sagitta clamping"
    );
    assert!(rep.min_interior_jacobian_ratio > 0.0);
    // Edge [0, 1] kept its pre-existing curved position verbatim
    assert_eq!(
        sm.edge_node_list()
            .iter()
            .find(|&&(k, _)| k == [0, 1])
            .unwrap()
            .1,
        [0.5, 0.12, 0.0]
    );

    // 2. Periodic 2D sheet terminating at periodic boundaries with mirrored open tips
    let mut m = Model::new_2d();
    let box_ = m.rect("air", (0.0, 0.0), (2.0, 2.0));
    let seg_a = m.segment("seg_a", (0.0, 1.0), (0.6, 1.0));
    let seg_b = m.segment("seg_b", (1.4, 1.0), (2.0, 1.0));
    m.sheet("sh_a", seg_a, 0.0);
    m.sheet("sh_b", seg_b, 0.0);
    m.overlay_full(&[("air", box_, RegionKind::Material, None)], &[]);
    m.periodic(
        "px",
        Selector::parse("plane(x = 0)").unwrap(),
        Selector::parse("plane(x = 2)").unwrap(),
        (2.0, 0.0, 0.0),
    );
    let ev = m.eval(Tier::Complex).unwrap();
    let mut g = mesh_evaluated(ev, &MeshPlan::simple(0.25)).unwrap();
    let mut sh_labs = g.labels.boundary("sh_a");
    sh_labs.extend(g.labels.boundary("sh_b"));
    let src_labs = g
        .eval
        .select_labels(&Selector::Plane(geom::model::Axis::X, 0.0.into(), None))
        .unwrap();
    let dst_labs = g
        .eval
        .select_labels(&Selector::Plane(geom::model::Axis::X, 2.0.into(), None))
        .unwrap();
    let periodic = vec![(src_labs.clone(), dst_labs.clone(), [2.0, 0.0])];
    let rep_p = apply_quarter_point_2d_periodic(&mut g.mesh, &sh_labs, &[], 0.25, &periodic);
    assert!(rep_p.shifted_edges > 0);
    assert!(rep_p.min_interior_jacobian_ratio > 0.0);

    // Every QP edge on x = 2 must match its shifted periodic partner on x = 0 within tol
    let en_map: BTreeMap<[u32; 2], [f64; 3]> = g.mesh.edge_node_list().into_iter().collect();
    let mut checked_twin = false;
    for &[a, b] in &g.mesh.qp_edge_list() {
        let pa = g.mesh.point(a as usize);
        let pb = g.mesh.point(b as usize);
        if (pa[0] - 2.0).abs() < 1e-9 && (pb[0] - 2.0).abs() < 1e-9 {
            let q_dst = en_map[&[a, b]];
            let has_src = g.mesh.qp_edge_list().iter().any(|&[sa, sb]| {
                let q_src = en_map[&[sa, sb]];
                (q_src[0] + 2.0 - q_dst[0]).hypot(q_src[1] - q_dst[1]) < 1e-9
            });
            assert!(
                has_src,
                "missing congruent periodic src QP edge for {q_dst:?}"
            );
            checked_twin = true;
        }
    }
    assert!(
        checked_twin,
        "expected QP edge along periodic x = 0 / x = 2 walls"
    );
}

#[test]
fn triangle_quad_deg6_and_deg8_and_1d_facets_exact_on_affine_triangle() {
    // Skewed, rotated, translated affine triangle K
    let v0 = [-0.7_f64, 1.2_f64];
    let v1 = [1.8_f64, 0.4_f64];
    let v2 = [0.3_f64, 2.9_f64];
    let det_j: f64 = (v1[0] - v0[0]) * (v2[1] - v0[1]) - (v2[0] - v0[0]) * (v1[1] - v0[1]);
    let area = 0.5 * det_j.abs();

    let fact = |n: usize| -> f64 { (1..=n).map(|k| k as f64).product() };

    for (deg, expected_n) in [(6, 12), (8, 16)] {
        let q = quad_rule(2, deg);
        assert_eq!(q.w.len(), expected_n);
        assert!(q.w.iter().all(|&w| w > 0.0));
        // Integrate (x - 0.3)^p * (y - 1.1)^q == affine pushforward vs exact binomial expansion in barycentric coords!
        for total in 0..=deg {
            for p in 0..=total {
                let qpow = total - p;
                let mut quad_val = 0.0;
                for (lam, &wt) in q.lam.iter().zip(&q.w) {
                    let x = lam[0] * v0[0] + lam[1] * v1[0] + lam[2] * v2[0];
                    let y = lam[0] * v0[1] + lam[1] * v1[1] + lam[2] * v2[1];
                    quad_val += area * wt * (x - 0.3).powi(p as i32) * (y - 1.1).powi(qpow as i32);
                }
                // Expand [(x0-0.3) l0 + (x1-0.3) l1 + (x2-0.3) l2]^p * [(y0-1.1) l0 + ...]^qpow analytically
                let dx = [v0[0] - 0.3, v1[0] - 0.3, v2[0] - 0.3];
                let dy = [v0[1] - 1.1, v1[1] - 1.1, v2[1] - 1.1];
                let mut exact = 0.0;
                for a1 in 0..=p {
                    for b1 in 0..=p - a1 {
                        let c1 = p - a1 - b1;
                        let cp = fact(p) / (fact(a1) * fact(b1) * fact(c1))
                            * dx[0].powi(a1 as i32)
                            * dx[1].powi(b1 as i32)
                            * dx[2].powi(c1 as i32);
                        for a2 in 0..=qpow {
                            for b2 in 0..=qpow - a2 {
                                let c2 = qpow - a2 - b2;
                                let cq = fact(qpow) / (fact(a2) * fact(b2) * fact(c2))
                                    * dy[0].powi(a2 as i32)
                                    * dy[1].powi(b2 as i32)
                                    * dy[2].powi(c2 as i32);
                                let (a, b, c) = (a1 + a2, b1 + b2, c1 + c2);
                                let ref_int =
                                    2.0 * fact(a) * fact(b) * fact(c) / fact(a + b + c + 2);
                                exact += area * cp * cq * ref_int;
                            }
                        }
                    }
                }
                assert!(
                    (quad_val - exact).abs() < 1e-11 * exact.abs().max(1.0),
                    "affine tri deg {deg} ({p},{qpow}): {quad_val} vs {exact}"
                );
            }
        }
    }

    // Check 1D 4-point (deg 7) and 5-point (deg 9) Gauss-Legendre on affine interval [a, b]
    let (a, b) = (-1.5_f64, 3.2_f64);
    let len = b - a;
    for (deg, expected_n) in [(7usize, 4usize), (9usize, 5usize)] {
        let fq = facet_rule_degree(1, deg);
        assert_eq!(fq.w.len(), expected_n);
        for d in 0..=deg {
            let val: f64 = fq
                .lam
                .iter()
                .zip(&fq.w)
                .map(|(l, &w)| {
                    let x = l[0] * a + l[1] * b;
                    len * w * x.powi(d as i32)
                })
                .sum();
            let exact = (b.powi((d + 1) as i32) - a.powi((d + 1) as i32)) / (d as f64 + 1.0);
            assert!(
                (val - exact).abs() < 1e-12 * exact.abs().max(1.0),
                "affine 1D GL deg {deg} x^{d}: {val} vs {exact}"
            );
        }
    }
}
