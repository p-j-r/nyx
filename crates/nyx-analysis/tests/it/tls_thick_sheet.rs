// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! AF-6 integration tests for 3D thick-sheet (`thickness > 0`) and etched-trench (`etch_depth > 0`)
//! TLS surface participation classification (`MA`, `MS`, `SA`) in `nyx-analysis`.

use femcore::meshing::{mesh_model, MeshPlan};
use geom::expr::Expr;
use geom::model::Model;
use geom::select::Selector;
use nyx_analysis::{tls_participation_with_params, TlsReport};
use nyx_dfs::{solve_electrostatics, Bc, BcKind, Problem, Study};
use nyx_physics::Mesh;
use serde_json::json;

const W_TRACE: f64 = 10.0e-6;
const G_GAP: f64 = 6.0e-6;
const EPS_SI: f64 = 11.45;
const EPS_OX: f64 = 10.0;
const T_OX: f64 = 2.0e-9;
const HALF_BOX: f64 = 35.0e-6;
const H_SUB: f64 = 35.0e-6;
const H_AIR: f64 = 35.0e-6;

fn solve_thick_cpw_3d(t_metal: f64, t_etch: f64, h_global: f64, h_edge: f64) -> TlsReport {
    let pt = |x: f64, y: f64| [Expr::Num(x), Expr::Num(y)];
    let l_y = 10.0e-6;
    let a = W_TRACE / 2.0;
    let b = a + G_GAP;

    let mut m = Model::new_3d();
    let sub = m.box_("substrate", (-HALF_BOX, 0.0, -H_SUB), (HALF_BOX, l_y, 0.0));
    let vac = m.box_("vacuum", (-HALF_BOX, 0.0, 0.0), (HALF_BOX, l_y, H_AIR));

    let trace_p = m.polygons("trace_p", vec![vec![pt(-a, 0.0), pt(a, 0.0), pt(a, l_y), pt(-a, l_y)]], vec![]);
    let gnd_l_p =
        m.polygons("gnd_l_p", vec![vec![pt(-HALF_BOX, 0.0), pt(-b, 0.0), pt(-b, l_y), pt(-HALF_BOX, l_y)]], vec![]);
    let gnd_r_p =
        m.polygons("gnd_r_p", vec![vec![pt(b, 0.0), pt(HALF_BOX, 0.0), pt(HALF_BOX, l_y), pt(b, l_y)]], vec![]);

    m.sheet_thick("trace", trace_p, 0.0, t_metal, t_etch);
    m.sheet_thick("gnd_l", gnd_l_p, 0.0, t_metal, t_etch);
    m.sheet_thick("gnd_r", gnd_r_p, 0.0, t_metal, t_etch);
    m.overlay(&[("substrate", sub), ("vacuum", vac)]);

    for edge_sel in ["trace:edge", "gnd_l:edge", "gnd_r:edge"] {
        m.size(
            &format!("sz_{}", edge_sel.replace(':', "_")),
            Selector::parse(edge_sel).unwrap(),
            Some(Expr::Num(h_edge)),
            None,
            None,
        );
    }
    m.size("sz_trace_face", Selector::Name("trace".into()), Some(Expr::Num(h_edge * 2.0)), None, None);

    let g = mesh_model(&m.list, &MeshPlan::simple(h_global)).unwrap();
    let sub_dom = g.domain("substrate").unwrap();
    let vac_dom = g.domain("vacuum").unwrap();

    if t_metal > 0.0 {
        for lab in g.boundary("trace") {
            assert_eq!(g.labels.sheet_thickness_m.get(&lab).copied(), Some(t_metal));
        }
    }
    if t_etch > 0.0 {
        for lab in g.boundary("trace") {
            assert_eq!(g.labels.sheet_etch_depth_m.get(&lab).copied(), Some(t_etch));
        }
    }

    let mut prob = Problem::new(Study::Electrostatic, 2);
    prob.materials.set(sub_dom, "eps_r", EPS_SI);
    prob.materials.set(vac_dom, "eps_r", 1.0);
    prob.domain_names.insert(sub_dom, "substrate".into());
    prob.domain_names.insert(vac_dom, "vacuum".into());

    let trace_labs = g.boundary("trace");
    let mut gnd_labs = g.boundary("gnd_l");
    gnd_labs.extend(g.boundary("gnd_r"));

    prob.bcs = vec![
        Bc { labels: trace_labs, kind: BcKind::Terminal("trace".into()) },
        Bc { labels: gnd_labs, kind: BcKind::Ground },
    ];

    let res = solve_electrostatics(&g.mesh, &prob).unwrap();
    let ex_mesh = Mesh::from_solver_mesh(&g.mesh).unwrap();
    let params = json!({
        "solution": 0,
        "t_ma": T_OX,
        "t_ms": T_OX,
        "t_sa": T_OX,
        "eps_ma": EPS_OX,
        "eps_ms": EPS_SI,
        "eps_sa": EPS_OX,
        "tan_delta_ma": 1.0e-3,
        "tan_delta_ms": 1.0e-3,
        "tan_delta_sa": 1.0e-3,
    });
    tls_participation_with_params(&ex_mesh, &res, &params).unwrap()
}

#[test]
fn thick_sheet_and_trench_3d_tls_classification_disables_knife_edge_double_counting() {
    let rep_base = solve_thick_cpw_3d(150.0e-9, 0.0, 9.0e-6, 1.5e-6);
    assert!(rep_base.p_ma > 0.0, "expected positive MA participation on thick 3D conductor");
    assert!(rep_base.p_ms > 0.0, "expected positive MS participation on thick 3D conductor");
    assert!(rep_base.p_sa > 0.0, "expected positive SA participation on uncovered substrate");
    assert!(
        (rep_base.p_total - (rep_base.p_ma + rep_base.p_ms + rep_base.p_sa)).abs() < 1e-15,
        "p_total must equal p_ma + p_ms + p_sa"
    );
    // Resolved 3D thick sheet must NOT apply the 1D singular knife-edge tube correction
    assert_eq!(rep_base.p_ma_edge, 0.0);
    assert_eq!(rep_base.p_ms_edge, 0.0);
    assert_eq!(rep_base.p_sa_edge, 0.0);
    assert_eq!(rep_base.edge_cutoff_m, 0.0);
    assert_eq!(rep_base.convergence_check["perimeter_segments"].as_u64(), Some(0));
    assert!((rep_base.convergence_check["d_film_m"].as_f64().unwrap() - 150.0e-9).abs() < 1e-15);

    // Adding an 80 nm substrate trench etch exposes vertical SA trench sidewalls and increases p_sa
    let rep_trench = solve_thick_cpw_3d(150.0e-9, 80.0e-9, 9.0e-6, 1.5e-6);
    assert_eq!(rep_trench.p_ma_edge, 0.0);
    assert_eq!(rep_trench.p_ms_edge, 0.0);
    assert_eq!(rep_trench.p_sa_edge, 0.0);
    assert!(
        rep_trench.p_sa > 0.0 && rep_trench.p_ma > 0.0 && rep_trench.p_ms > 0.0,
        "trench CPW must classify MA, MS, and SA (including vertical trench sidewalls)"
    );
}

#[test]
fn bug_k3_repro_half_cpw_3d_vs_2d() {
    use femcore::meshing::geomdrive::{evaluate, mesh_geom_2d, GeomMeshOpts};
    use geom::model::RegionKind;

    let (w_half, g_gap, t_metal, half_box, t_ox, eps_ox, eps_sub) =
        (3.0e-6, 3.0e-6, 150.0e-9, 40.0e-6, 10.0e-9, 10.0, 11.45);
    let b = w_half + g_gap;

    let tls_params = json!({
        "solution": 0,
        "t_ma": t_ox,
        "t_ms": t_ox,
        "t_sa": t_ox,
        "eps_ma": eps_ox,
        "eps_ms": eps_ox,
        "eps_sa": eps_ox,
        "tan_delta_ma": 1.0e-3,
        "tan_delta_ms": 1.0e-3,
        "tan_delta_sa": 1.0e-3,
    });

    let solve_2d = |d_etch: f64| -> TlsReport {
        let mut m = Model::new_2d();
        let sub = m.rect("substrate", (0.0, -half_box), (half_box, 0.0));
        let vac_top = m.rect("vac_top", (0.0, 0.0), (half_box, half_box));
        let vac = if d_etch > 0.0 {
            let trench_v = m.rect("trench_v", (w_half, -d_etch), (b, 0.0));
            m.union("vacuum", &[vac_top, trench_v])
        } else {
            vac_top
        };
        let trace = m.rect("trace", (0.0, 0.0), (w_half, t_metal));
        let gnd = m.rect("gnd", (b, 0.0), (half_box, t_metal));
        m.overlay_full(
            &[
                ("substrate", sub, RegionKind::Material, None),
                ("vacuum", vac, RegionKind::Material, None),
                ("trace", trace, RegionKind::Hole, None),
                ("gnd", gnd, RegionKind::Hole, None),
            ],
            &[],
        );
        m.size("sz_tr_r", Selector::Name("trace.right".into()), Some(Expr::Num(30.0e-9)), None, None);
        m.size("sz_gnd_l", Selector::Name("gnd.left".into()), Some(Expr::Num(30.0e-9)), None, None);
        m.size("sz_tr_t", Selector::Name("trace.top".into()), Some(Expr::Num(80.0e-9)), None, None);
        if d_etch > 0.0 {
            m.size(
                "sz_gap",
                Selector::parse("in_box([2.9e-6, -1e-7], [6.1e-6, 1e-7])").unwrap(),
                Some(Expr::Num(120.0e-9)),
                None,
                None,
            );
        }
        let g = mesh_geom_2d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(2.0e-6)).unwrap();
        let sub_dom = g.domain("substrate").unwrap();
        let vac_dom = g.domain("vacuum").unwrap();
        let mut trace_labs = Vec::new();
        let mut gnd_labs = Vec::new();
        let tol = 1e-8;
        for f in 0..g.mesh.n_facets() {
            let fv = g.mesh.facet(f);
            let p0 = g.mesh.point(fv[0] as usize);
            let p1 = g.mesh.point(fv[1] as usize);
            let xm = 0.5 * (p0[0] + p1[0]);
            let zm = 0.5 * (p0[1] + p1[1]);
            let lab = g.mesh.facet_labels[f];
            if zm >= -tol && zm <= t_metal + tol {
                if xm <= w_half + tol && xm >= -tol && !(xm < tol && zm > tol && zm < t_metal - tol) {
                    if !trace_labs.contains(&lab) {
                        trace_labs.push(lab);
                    }
                } else if xm >= b - tol
                    && !(xm > half_box - tol && zm > tol && zm < t_metal - tol)
                    && !gnd_labs.contains(&lab)
                {
                    gnd_labs.push(lab);
                }
            }
        }
        let mut prob = Problem::new(Study::Electrostatic, 2);
        prob.materials.set(sub_dom, "eps_r", eps_sub);
        prob.materials.set(vac_dom, "eps_r", 1.0);
        prob.bcs = vec![
            Bc { labels: trace_labs, kind: BcKind::Terminal("trace".into()) },
            Bc { labels: gnd_labs, kind: BcKind::Ground },
        ];
        let res = solve_electrostatics(&g.mesh, &prob).unwrap();
        let ex_mesh = Mesh::from_solver_mesh(&g.mesh).unwrap();
        tls_participation_with_params(&ex_mesh, &res, &tls_params).unwrap()
    };

    let solve_3d = |d_etch: f64, h_glob: f64, h_edge: f64| -> TlsReport {
        let pt = |x: f64, y: f64| [Expr::Num(x), Expr::Num(y)];
        let l_y = 6.0e-6;
        let mut m = Model::new_3d();
        let sub = m.box_("substrate", (0.0, 0.0, -half_box), (half_box, l_y, 0.0));
        let vac = m.box_("vacuum", (0.0, 0.0, 0.0), (half_box, l_y, half_box));
        let trace_p =
            m.polygons("trace_p", vec![vec![pt(0.0, 0.0), pt(w_half, 0.0), pt(w_half, l_y), pt(0.0, l_y)]], vec![]);
        let gnd_p =
            m.polygons("gnd_p", vec![vec![pt(b, 0.0), pt(half_box, 0.0), pt(half_box, l_y), pt(b, l_y)]], vec![]);
        m.sheet_thick("trace", trace_p, 0.0, t_metal, d_etch);
        m.sheet_thick("gnd", gnd_p, 0.0, t_metal, d_etch);
        m.overlay(&[("substrate", sub), ("vacuum", vac)]);
        if h_edge > 0.0 {
            for sel in ["trace:edge", "gnd:edge"] {
                m.size(
                    &format!("sz_{}", sel.replace(':', "_")),
                    Selector::parse(sel).unwrap(),
                    Some(Expr::Num(h_edge)),
                    None,
                    None,
                );
            }
        }
        let g = mesh_model(&m.list, &MeshPlan::simple(h_glob)).unwrap();
        let sub_dom = g.domain("substrate").unwrap();
        let vac_dom = g.domain("vacuum").unwrap();
        let mut prob = Problem::new(Study::Electrostatic, 2);
        prob.materials.set(sub_dom, "eps_r", eps_sub);
        prob.materials.set(vac_dom, "eps_r", 1.0);
        prob.domain_names.insert(sub_dom, "substrate".into());
        prob.domain_names.insert(vac_dom, "vacuum".into());
        prob.bcs = vec![
            Bc { labels: g.boundary("trace"), kind: BcKind::Terminal("trace".into()) },
            Bc { labels: g.boundary("gnd"), kind: BcKind::Ground },
        ];
        let res = solve_electrostatics(&g.mesh, &prob).unwrap();
        let ex_mesh = Mesh::from_solver_mesh(&g.mesh).unwrap();
        tls_participation_with_params(&ex_mesh, &res, &tls_params).unwrap()
    };

    for d_etch in [0.0, 5.0e-6, 30.0e-6] {
        let r2 = solve_2d(d_etch);
        let r3 = solve_3d(d_etch, 4.0e-6, 0.6e-6);
        assert_eq!(
            r3.convergence_check["mode"].as_str(),
            Some("resolved_3d_interface_integral"),
            "3D thick sheet at d={d_etch:e} must report resolved_3d_interface_integral"
        );
        assert_eq!(r3.edge_cutoff_m, 0.0);
        assert_eq!(r3.p_ma_edge, 0.0);
        assert_eq!(r3.p_ms_edge, 0.0);
        assert_eq!(r3.p_sa_edge, 0.0);
        assert!(r3.p_ma > 0.0 && r3.p_ms > 0.0 && r3.p_sa > 0.0);
        let tot_ratio = r3.p_total / r2.p_total;
        if d_etch > 0.0 {
            let sa_ratio = r3.p_sa / r2.p_sa;
            let ms_ratio = r3.p_ms / r2.p_ms;
            assert!(
                (0.75..=1.25).contains(&tot_ratio),
                "BUG-K3 d={d_etch:e}: 3D p_total ({:.4e}) vs 2D ({:.4e}), ratio={tot_ratio:.3}",
                r3.p_total,
                r2.p_total
            );
            assert!(
                (0.75..=1.25).contains(&sa_ratio) && r3.p_sa > 1.0e-3,
                "BUG-K3 d={d_etch:e}: 3D p_sa ({:.4e}) vs 2D ({:.4e}), ratio={sa_ratio:.3}",
                r3.p_sa,
                r2.p_sa
            );
            assert!(
                (0.75..=1.25).contains(&ms_ratio),
                "BUG-K3 d={d_etch:e}: 3D p_ms ({:.4e}) vs 2D ({:.4e}), ratio={ms_ratio:.3}",
                r3.p_ms,
                r2.p_ms
            );
        } else {
            assert!(
                (0.7..=1.5).contains(&tot_ratio),
                "BUG-K3 d=0: 3D p_total ({:.4e}) vs 2D ({:.4e}), ratio={tot_ratio:.3}",
                r3.p_total,
                r2.p_total
            );
        }
    }
}
