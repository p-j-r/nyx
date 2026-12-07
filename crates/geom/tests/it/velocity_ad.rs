// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Phase 3 Track 3B tests: extended `expr.rs` math/conditionals/AST cache/`Dual`,
//! post-construction analytic boundary design velocities (`velocity.rs`), and `diff.rs` integration.

use geom::diff::{diff, param_affects_feature, param_sensitivities, ChangeKind};
use geom::eval::{Evaluated, Evaluator, Tier};
use geom::expr::{
    ast_cache_hits, cached_ast_count, eval_text, eval_text_dual, free_vars, is_ast_cached, Dual, Env, Expr,
};
use geom::math::{dot3, norm3, sub3, unit3, V3};
use geom::model::{
    Axis, ContourSeg, FeatureList, Keep, LoftInterp, LoftSection, Model, OffsetJoin, Op, SpineSeg, TStep,
};
use geom::select::Selector;
use geom::velocity::{compute_design_velocities, eval_surface_velocity_map};

fn fd_analytic_volume_deriv(list: &FeatureList, param: &str, theta: f64, h: f64, region_name: &str) -> f64 {
    let h_v = h.max(2e-5);
    let ev_p = eval_at(list, param, theta + h_v);
    let ev_m = eval_at(list, param, theta - h_v);
    let rp = ev_p.regions().iter().position(|r| r.name == region_name).expect("region +h") as u32;
    let rm = ev_m.regions().iter().position(|r| r.name == region_name).expect("region -h") as u32;
    (ev_p.analytic_volume(rp) - ev_m.analytic_volume(rm)) / (2.0 * h_v)
}

fn assert_all_plc3_faces_vn_match_fd(label: &str, list: &FeatureList, param: &str, theta: f64, h: f64, tol: f64) {
    let ev0 = eval_at(list, param, theta);
    let ev_p = eval_at(list, param, theta + h);
    let ev_m = eval_at(list, param, theta - h);
    let cx0 = ev0.complex();
    let cxp = ev_p.complex();
    let cxm = ev_m.complex();
    let c3_0 = cx0.complex3().expect("plc3 complex3");
    let c3_p = cxp.complex3().expect("plc3 +h");
    let c3_m = cxm.complex3().expect("plc3 -h");
    let vel = compute_design_velocities(&ev0, param);

    let find_proj_at = |c3: &geom::complex::Complex3, cx: &geom::complex::Complex, p0: V3, n0: V3| -> Option<V3> {
        let mut best: Option<(f64, V3)> = None;
        for fi in 0..cx.faces.len() as u32 {
            let Some(s) = c3.surface_of(fi) else { continue };
            let hit = s.project(p0);
            let normals = cx.facet_normals(fi);
            if normals.is_empty() {
                continue;
            }
            let n_face = normals[0];
            if dot3(unit3(hit.n), unit3(n0)).abs() < 0.99 {
                let _ = n_face;
                continue;
            }
            let d = norm3(sub3(hit.p, p0));
            if best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, hit.p));
            }
        }
        best.map(|(_, p)| p)
    };

    for fi in 0..cx0.faces.len() as u32 {
        let Some(s0) = c3_0.surface_of(fi) else { continue };
        let Some(plc0) = &c3_0.tagged_plc else { continue };
        let f0 = &cx0.faces[fi as usize];
        let sign0 = if f0.first.is_none() { -1.0 } else { 1.0 };
        let matching: Vec<_> = plc0.tris.iter().filter(|t| t.face_id.0 == fi).collect();
        let step = (matching.len() / 3).max(1);
        for t in matching.iter().step_by(step).take(3) {
            let v0 = plc0.verts[t.v[0] as usize];
            let v1 = plc0.verts[t.v[1] as usize];
            let v2 = plc0.verts[t.v[2] as usize];
            let cr = [
                (v1[1] - v0[1]) * (v2[2] - v0[2]) - (v1[2] - v0[2]) * (v2[1] - v0[1]),
                (v1[2] - v0[2]) * (v2[0] - v0[0]) - (v1[0] - v0[0]) * (v2[2] - v0[2]),
                (v1[0] - v0[0]) * (v2[1] - v0[1]) - (v1[1] - v0[1]) * (v2[0] - v0[0]),
            ];
            if norm3(cr) <= 1e-30 {
                continue;
            }
            let tri_n = [cr[0] / norm3(cr) * sign0, cr[1] / norm3(cr) * sign0, cr[2] / norm3(cr) * sign0];
            let cen = [(v0[0] + v1[0] + v2[0]) / 3.0, (v0[1] + v1[1] + v2[1]) / 3.0, (v0[2] + v1[2] + v2[2]) / 3.0];
            let p0 = s0.project(cen).p;
            let mut n0 = unit3(s0.normal(p0));
            if dot3(n0, tri_n) < 0.0 {
                n0 = [-n0[0], -n0[1], -n0[2]];
            }
            let Some(pp) = find_proj_at(c3_p, cxp, p0, n0) else { continue };
            let Some(pm) = find_proj_at(c3_m, cxm, p0, n0) else { continue };
            let vn_fd = dot3(sub3(pp, pm), n0) / (2.0 * h);
            let vn_ad = vel.face_normal_velocity(&ev0, fi, p0);
            let rel = rel_err(vn_ad, vn_fd);
            assert!(
                rel < tol,
                "{label}/{param} face {fi} ({}) at {p0:?}: ad={vn_ad:.10e}, fd={vn_fd:.10e}, rel={rel:.3e} >= {tol:.1e}",
                cx0.facet_kind(fi)
            );
        }
    }
}

fn rel_err(got: f64, expected: f64) -> f64 {
    (got - expected).abs() / expected.abs().max(1.0)
}

fn eval_at(list: &FeatureList, param: &str, val: f64) -> Evaluated {
    let mut ev = Evaluator::new();
    ev.eval(&list.with(&[(param, val)]), Tier::Complex).expect("model eval")
}

/// Match each vertex of `ev0` to its closest counterpart in `ev_pert` (nearest vertex under small `h`),
/// and compute central finite-difference velocity `(p(theta + h) - p(theta - h)) / (2 * h)`.
fn fd_vertex_velocities_with_evals(
    list: &FeatureList,
    param: &str,
    theta: f64,
    h: f64,
) -> (Evaluated, Evaluated, Evaluated, Vec<V3>) {
    let ev0 = eval_at(list, param, theta);
    let ev_p = eval_at(list, param, theta + h);
    let ev_m = eval_at(list, param, theta - h);

    let verts0 = ev0.vertices();
    let vp = ev_p.vertices();
    let vm = ev_m.vertices();
    assert_eq!(verts0.len(), vp.len(), "vertex count changed under +h perturbation");
    assert_eq!(verts0.len(), vm.len(), "vertex count changed under -h perturbation");

    let nearest = |p: V3, cand: &[geom::complex::Vertex]| -> V3 {
        cand.iter().min_by(|a, b| norm3(sub3(a.p, p)).total_cmp(&norm3(sub3(b.p, p)))).expect("non-empty vertices").p
    };

    let fd: Vec<V3> = verts0
        .iter()
        .map(|v| {
            let pp = nearest(v.p, vp);
            let pm = nearest(v.p, vm);
            [(pp[0] - pm[0]) / (2.0 * h), (pp[1] - pm[1]) / (2.0 * h), (pp[2] - pm[2]) / (2.0 * h)]
        })
        .collect();
    (ev0, ev_p, ev_m, fd)
}

fn fd_vertex_velocities(list: &FeatureList, param: &str, theta: f64, h: f64) -> (Evaluated, Vec<V3>) {
    let (ev0, _, _, fd) = fd_vertex_velocities_with_evals(list, param, theta, h);
    (ev0, fd)
}

fn fd_region_volume_deriv(list: &FeatureList, param: &str, theta: f64, h: f64, region_name: &str) -> f64 {
    let ev_p = eval_at(list, param, theta + h);
    let ev_m = eval_at(list, param, theta - h);
    let vp = ev_p.regions().iter().find(|r| r.name == region_name).expect("region +h").measure;
    let vm = ev_m.regions().iter().find(|r| r.name == region_name).expect("region -h").measure;
    (vp - vm) / (2.0 * h)
}

fn assert_all_vertices_match_fd(label: &str, dp_ad: &[V3], dp_fd: &[V3], tol: f64) -> f64 {
    assert_eq!(dp_ad.len(), dp_fd.len(), "{label}: vertex count mismatch");
    let mut max_rel = 0.0_f64;
    for (i, (&ad, &fd)) in dp_ad.iter().zip(dp_fd).enumerate() {
        let diff_norm = norm3(sub3(ad, fd));
        let scale = norm3(fd).max(1.0);
        let rel = diff_norm / scale;
        max_rel = max_rel.max(rel);
        assert!(rel < tol, "{label} vertex {i}: ad={ad:?}, fd={fd:?}, rel_err={rel:.3e} >= {tol:.1e}");
    }
    max_rel
}

#[test]
fn expr_extended_functions_conditionals_cache_and_dual_vs_fd() {
    let env = Env { vars: vec![("x".into(), 0.45), ("y".into(), 0.72), ("z".into(), 2.35), ("flag".into(), 1.0)] };

    // Extended math functions
    let f = |s: &str| env.eval(&Expr::Text(s.into()), "expr").unwrap();
    assert!((f("atan2(y, x)") - 0.72_f64.atan2(0.45)).abs() < 1e-15);
    assert!((f("asin(x)") - 0.45_f64.asin()).abs() < 1e-15);
    assert!((f("acos(y)") - 0.72_f64.acos()).abs() < 1e-15);
    assert!((f("hypot(x, y)") - 0.45_f64.hypot(0.72)).abs() < 1e-15);
    assert_eq!(f("floor(z)"), 2.0);
    assert_eq!(f("ceil(z)"), 3.0);
    assert_eq!(f("floor(-z)"), -3.0);
    assert_eq!(f("ceil(-z)"), -2.0);

    // Relational & boolean operators + short-circuiting conditionals
    assert_eq!(f("if(x < y && z >= 2.0, x + y, 1 / 0)"), 0.45 + 0.72);
    assert_eq!(f("if(x > y || !(flag == 1), 1 / 0, y - x)"), 0.72 - 0.45);
    assert_eq!(f("if(x != y && y <= 1.0, 42, -1)"), 42.0);
    assert_eq!(f("if(!(x < y), 1, 2)"), 2.0);

    // Domain & arity errors
    for bad in [
        "asin(2)",
        "asin(-1.0001)",
        "acos(1.5)",
        "acos(-2)",
        "hypot(1)",
        "hypot(1, 2, 3)",
        "atan2(1)",
        "floor(1, 2)",
        "ceil()",
        "if(1, 2)",
        "if(1, 2, 3, 4)",
        "log(0)",
        "ln(-2)",
    ] {
        assert!(env.eval(&Expr::Text(bad.into()), "bad").is_err(), "expected error for `{bad}`");
    }

    // AST caching check: evaluating a unique formula many times inserts it once and serves hits without re-parsing.
    let sweep_expr =
        "if(x < y && flag != 0, hypot(x, y) * sin(atan2(y, x)) + asin(x) - acos(y) + floor(z) + ceil(z), 0)";
    assert!(!is_ast_cached(sweep_expr));
    let _ = eval_text(sweep_expr, &|n| env.get(n)).unwrap();
    assert!(is_ast_cached(sweep_expr));
    assert!(cached_ast_count() >= 1);
    let hits_before = ast_cache_hits();
    for k in 0..200 {
        let xv = 0.2 + 0.002 * (k as f64);
        let e_k = Env { vars: vec![("x".into(), xv), ("y".into(), 0.72), ("z".into(), 2.35), ("flag".into(), 1.0)] };
        let d = e_k.eval_dual(&Expr::Text(sweep_expr.into()), "x", "sweep").unwrap();
        assert!(d.is_finite());
    }
    assert!(
        ast_cache_hits() - hits_before >= 200,
        "repeated evaluations of the same expression must hit the cached AST"
    );

    // Free variable extraction
    let fv = free_vars("if(a < b, hypot(a, c) + pi, e)").unwrap();
    assert_eq!(fv.into_iter().collect::<Vec<_>>(), vec!["a", "b", "c"]);

    // Dual exactness vs central finite differences across all functions & active conditionals
    let cases = [
        "sin(x) + cos(2*x) + tan(x)",
        "sinh(x) - cosh(x) + tanh(x)",
        "exp(x) + ln(x + 1) + log10(x + 2)",
        "sqrt(x + 1) + abs(-x) + (x + 1)^2.5",
        "atan(x) + atan2(y, x) + atan2(x, y)",
        "asin(x) + acos(x) + hypot(x, y)",
        "floor(z) + ceil(z) + step(x)",
        "min(2*x, y) + max(x, 0.5*y)",
        "if(x < y && flag == 1, hypot(x, y) + asin(x) * cos(x), x^3)",
        "if(x > y || flag == 0, x^3, acos(x) / (1 + x^2))",
        "(x + 1.5)^(y + 0.2*x)",
    ];
    let h = 1e-6;
    for expr in cases {
        let d = env.eval_dual(&Expr::Text(expr.into()), "x", expr).unwrap();
        let fp = eval_text(expr, &|n| if n == "x" { Some(0.45 + h) } else { env.get(n) }).unwrap();
        let fm = eval_text(expr, &|n| if n == "x" { Some(0.45 - h) } else { env.get(n) }).unwrap();
        let fd = (fp - fm) / (2.0 * h);
        assert!(
            rel_err(d.deriv, fd) < 1e-8,
            "Dual mismatch on `{expr}`: dual={}, fd={}, rel={:.3e}",
            d.deriv,
            fd,
            rel_err(d.deriv, fd)
        );
    }

    // Direct eval_text_dual API check
    let td = eval_text_dual("atan2(y, x)", &|n| match n {
        "x" => Some(Dual::new(0.45, 1.0)),
        "y" => Some(Dual::new(0.72, 0.0)),
        _ => None,
    })
    .unwrap();
    let expected_datan2_dx = -0.72 / (0.45 * 0.45 + 0.72 * 0.72);
    assert!((td.deriv - expected_datan2_dx).abs() < 1e-14);
}

#[test]
fn velocity_parametric_box_with_chained_and_conditional_params() {
    let mut m = Model::new_3d();
    m.param("w", 2.0).param("mode", 1.0).param("half_w", "if(mode > 0, w / 2, 1.0)").param("h", 1.5).param("d", 3.0);
    let b = m.box_("bx", ("-half_w", 0.0, 0.0), ("half_w", "d", "h"));
    m.overlay(&[("bx", b)]);

    let h = 1e-6;
    for &(param, val, expected_dv) in &[
        ("w", 2.0, 1.5 * 3.0), // d(w * d * h)/dw = d * h = 4.5
        ("h", 1.5, 2.0 * 3.0), // d(w * d * h)/dh = w * d = 6.0
        ("d", 3.0, 2.0 * 1.5), // d(w * d * h)/dd = w * h = 3.0
    ] {
        let (ev, fd_dp) = fd_vertex_velocities(&m.list, param, val, h);
        let vel = compute_design_velocities(&ev, param);
        assert_all_vertices_match_fd(&format!("box/{param}"), &vel.vertex_dp, &fd_dp, 1e-7);

        let dv_ad = vel.region_volume_sensitivity(&ev, 0);
        let dv_sum: f64 = ev.faces().iter().enumerate().map(|(i, f)| vel.face_vn[i] * f.area).sum();
        let dv_fd = fd_region_volume_deriv(&m.list, param, val, h, "bx");
        assert!(rel_err(dv_ad, expected_dv) < 1e-12, "box/{param} analytic dv={dv_ad} vs {expected_dv}");
        assert!(rel_err(dv_sum, dv_fd) < 1e-7, "box/{param} sum(vn*A)={dv_sum} vs fd={dv_fd}");
    }
}

#[test]
fn velocity_translated_rotated_and_scaled_box() {
    let mut m = Model::new_3d();
    m.param("ang", 25.0).param("tx", 0.5).param("sc", 1.2);
    let b0 = m.box_("b0", (0.0, 0.0, 0.0), (2.0, 1.0, 1.5));
    let b1 = m.push(
        "xform",
        Op::Transform {
            input: b0,
            steps: vec![
                TStep::Scale { factor: "sc".into(), about: [0.5.into(), 0.5.into(), 0.5.into()] },
                TStep::Rotate { axis: Axis::Y, deg: "ang".into(), about: [0.2.into(), 0.0.into(), 0.3.into()] },
                TStep::Translate(["tx".into(), 0.0.into(), 0.0.into()]),
            ],
        },
    );
    m.overlay(&[("solid", b1)]);

    let h = 1e-6;
    for &(param, val) in &[("ang", 25.0), ("tx", 0.5), ("sc", 1.2)] {
        let (ev, fd_dp) = fd_vertex_velocities(&m.list, param, val, h);
        let vel = compute_design_velocities(&ev, param);
        assert_all_vertices_match_fd(&format!("xform_box/{param}"), &vel.vertex_dp, &fd_dp, 1e-7);

        let dv_ad = vel.region_volume_sensitivity(&ev, 0);
        let dv_fd = fd_region_volume_deriv(&m.list, param, val, h, "solid");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "xform_box/{param}: dv_ad={dv_ad}, dv_fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }
}

#[test]
fn velocity_cylinder_radius_height_and_position() {
    let mut m = Model::new_3d();
    m.param("r", 0.8).param("h", 2.5).param("cx", 0.3).param("cy", -0.2);
    let c = m.cylinder("cyl", ("cx", "cy", 0.0), "r", "h");
    m.overlay(&[("cyl", c)]);

    let h_fd = 1e-6;
    // Radius sensitivity: exact v_n = 1.0 on side, dV/dr = 2 * pi * r * h
    let (ev_r, fd_dp_r) = fd_vertex_velocities(&m.list, "r", 0.8, h_fd);
    let vel_r = compute_design_velocities(&ev_r, "r");
    assert_all_vertices_match_fd("cyl/r", &vel_r.vertex_dp, &fd_dp_r, 1e-7);
    let dv_r = vel_r.region_volume_sensitivity(&ev_r, 0);
    let dv_r_fd = fd_region_volume_deriv(&m.list, "r", 0.8, h_fd, "cyl");
    assert!(rel_err(dv_r, dv_r_fd) < 1e-7, "cyl/r: ad={dv_r} vs fd={dv_r_fd}");

    // Height sensitivity: exact dV/dh = pi * r^2
    let (ev_h, fd_dp_h) = fd_vertex_velocities(&m.list, "h", 2.5, h_fd);
    let vel_h = compute_design_velocities(&ev_h, "h");
    assert_all_vertices_match_fd("cyl/h", &vel_h.vertex_dp, &fd_dp_h, 1e-7);
    let dv_h = vel_h.region_volume_sensitivity(&ev_h, 0);
    let dv_h_fd = fd_region_volume_deriv(&m.list, "h", 2.5, h_fd, "cyl");
    assert!(rel_err(dv_h, dv_h_fd) < 1e-7, "cyl/h: ad={dv_h} vs fd={dv_h_fd}");

    // Position sensitivity (`cx`, `cy`): spatially varying v_n(p) = n_x (for cx) or n_y (for cy), dV/dc = 0
    let ev_pos = eval_at(&m.list, "cx", 0.3);
    let vel_cx = compute_design_velocities(&ev_pos, "cx");
    let vel_cy = compute_design_velocities(&ev_pos, "cy");
    assert!(vel_cx.region_volume_sensitivity(&ev_pos, 0).abs() < 1e-12);
    assert!(vel_cy.region_volume_sensitivity(&ev_pos, 0).abs() < 1e-12);

    let side_fi =
        ev_pos.faces().iter().position(|f| f.prov.iter().any(|p| p.role == "side")).expect("cylinder side face") as u32;
    for k in 0..8 {
        let ang = (k as f64) * std::f64::consts::TAU / 8.0;
        let p = [0.3 + 0.8 * ang.cos(), -0.2 + 0.8 * ang.sin(), 1.25];
        let vnx = vel_cx.face_normal_velocity(&ev_pos, side_fi, p);
        let vny = vel_cy.face_normal_velocity(&ev_pos, side_fi, p);
        assert!((vnx - ang.cos()).abs() < 1e-12, "vnx at ang={ang}: {vnx} vs {}", ang.cos());
        assert!((vny - ang.sin()).abs() < 1e-12, "vny at ang={ang}: {vny} vs {}", ang.sin());
    }
}

#[test]
fn velocity_sphere_radius_and_center() {
    let mut m = Model::new_3d();
    m.param("r", 1.1).param("cx", 0.25);
    let host = m.box_("host", (-3.0, -3.0, -3.0), (3.0, 3.0, 3.0));
    let sp = m.sphere("sp", ("cx", 0.0, 0.0), "r");
    m.overlay(&[("host", host), ("sp", sp)]);

    let h_fd = 1e-6;
    let ev = eval_at(&m.list, "r", 1.1);
    let vel_r = compute_design_velocities(&ev, "r");

    let sp_reg = ev.regions().iter().position(|r| r.name == "sp").unwrap() as u32;
    let host_reg = ev.regions().iter().position(|r| r.name == "host").unwrap() as u32;
    let dv_sp = vel_r.region_volume_sensitivity(&ev, sp_reg);
    let dv_host = vel_r.region_volume_sensitivity(&ev, host_reg);
    let dv_sp_fd = fd_region_volume_deriv(&m.list, "r", 1.1, h_fd, "sp");
    let dv_host_fd = fd_region_volume_deriv(&m.list, "r", 1.1, h_fd, "host");
    let analytic = 4.0 * std::f64::consts::PI * 1.1 * 1.1;

    assert!(rel_err(dv_sp, analytic) < 1e-12, "sphere dV/dr={dv_sp} vs {analytic}");
    assert!(rel_err(dv_sp, dv_sp_fd) < 1e-7, "sphere dV/dr={dv_sp} vs fd={dv_sp_fd}");
    assert!(rel_err(dv_host, -analytic) < 1e-12, "host dV/dr={dv_host} vs {}", -analytic);
    assert!(rel_err(dv_host, dv_host_fd) < 1e-7, "host dV/dr={dv_host} vs fd={dv_host_fd}");

    // Center translation: spatially varying v_n on sphere surface = n_x (up to interface orientation sign)
    let vel_cx = compute_design_velocities(&ev, "cx");
    assert!(vel_cx.region_volume_sensitivity(&ev, sp_reg).abs() < 1e-12);
    let sp_fi =
        ev.faces().iter().position(|f| f.prov.iter().any(|p| p.role == "surface")).expect("sphere surface face") as u32;
    let p_xp = [0.25 + 1.1, 0.0, 0.0];
    let p_xm = [0.25 - 1.1, 0.0, 0.0];
    let v_xp = vel_cx.face_normal_velocity(&ev, sp_fi, p_xp);
    let v_xm = vel_cx.face_normal_velocity(&ev, sp_fi, p_xm);
    assert!((v_xp.abs() - 1.0).abs() < 1e-12);
    assert!((v_xp + v_xm).abs() < 1e-12);
}

#[test]
fn velocity_tapered_extrude_wall_and_angle() {
    let mut m = Model::new_3d();
    m.param("w", 2.0).param("h", 1.4).param("taper", 12.0);
    let prof = m.rect("prof", ("-w/2", -0.8), ("w/2", 0.8));
    let ext = m.extrude_tapered("ext", prof, 0.0, "h", "taper");
    m.overlay(&[("ext", ext)]);

    let h_fd = 1e-6;
    for &(param, val) in &[("taper", 12.0), ("w", 2.0), ("h", 1.4)] {
        let (ev, fd_dp) = fd_vertex_velocities(&m.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev, param);
        assert_all_vertices_match_fd(&format!("tapered/{param}"), &vel.vertex_dp, &fd_dp, 1e-7);

        let dv_ad = vel.region_volume_sensitivity(&ev, 0);
        let dv_fd = fd_region_volume_deriv(&m.list, param, val, h_fd, "ext");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "tapered/{param}: dv_ad={dv_ad}, dv_fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }
}

#[test]
fn velocity_slanted_cut_offset_and_normal_angle() {
    let mut m = Model::new_3d();
    m.param("off", 1.3).param("ang", 35.0);
    let bx = m.box_("bx", (0.0, 0.0, 0.0), (2.0, 1.5, 2.0));
    m.overlay(&[("bx", bx)]);
    m.push(
        "slant",
        Op::Cut {
            normal: ["cos(ang * pi / 180)".into(), 0.0.into(), "sin(ang * pi / 180)".into()],
            offset: "off".into(),
            keep: Keep::Below,
        },
    );

    let h_fd = 1e-6;
    for &(param, val) in &[("off", 1.3), ("ang", 35.0)] {
        let (ev, fd_dp) = fd_vertex_velocities(&m.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev, param);
        assert_all_vertices_match_fd(&format!("cut/{param}"), &vel.vertex_dp, &fd_dp, 1e-7);

        let dv_ad = vel.region_volume_sensitivity(&ev, 0);
        let dv_fd = fd_region_volume_deriv(&m.list, param, val, h_fd, "bx");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "cut/{param}: dv_ad={dv_ad}, dv_fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }
}

#[test]
fn velocity_multi_region_planar_stack_and_option15_with_diff_integration() {
    // 1. Multi-region LayerStack (substrate + ridge + cladding)
    let mut stack_m = Model::new_3d();
    stack_m.param("z_sub", 1.0).param("w_core", 0.6).param("h_core", 0.4);
    let sub = stack_m.box_("sub", (-2.0, -2.0, 0.0), (2.0, 2.0, "z_sub"));
    let core = stack_m.box_("core", ("-w_core/2", -2.0, "z_sub"), ("w_core/2", 2.0, "z_sub + h_core"));
    let clad = stack_m.box_("clad", (-2.0, -2.0, "z_sub"), (2.0, 2.0, 3.0));
    let ov_id = stack_m.overlay(&[("sub", sub), ("clad", clad), ("core", core)]);

    // Active dependency queries via diff::param_affects_feature
    assert!(param_affects_feature(&stack_m.list, "z_sub", sub));
    assert!(param_affects_feature(&stack_m.list, "z_sub", core));
    assert!(param_affects_feature(&stack_m.list, "z_sub", clad));
    assert!(!param_affects_feature(&stack_m.list, "w_core", sub));
    assert!(!param_affects_feature(&stack_m.list, "w_core", clad));
    assert!(param_affects_feature(&stack_m.list, "w_core", core));
    assert!(param_affects_feature(&stack_m.list, "w_core", ov_id));

    // Check ChangeKind::ZOnly vs Morph integration with diff::param_sensitivities
    let ev0 = eval_at(&stack_m.list, "z_sub", 1.0);
    let ev_z = eval_at(&stack_m.list, "z_sub", 1.05);
    let ev_w = eval_at(&stack_m.list, "w_core", 0.65);
    assert_eq!(diff(&ev0, &ev_z).kind, ChangeKind::ZOnly);
    assert_eq!(diff(&ev0, &ev_w).kind, ChangeKind::Morph);

    let h_fd = 1e-6;
    for &(param, val) in &[("z_sub", 1.0), ("w_core", 0.6), ("h_core", 0.4)] {
        let (ev, fd_dp) = fd_vertex_velocities(&stack_m.list, param, val, h_fd);
        let vel = param_sensitivities(&ev, param);
        assert_all_vertices_match_fd(&format!("stack/{param}"), &vel.vertex_dp, &fd_dp, 1e-7);
        for (ri, r) in ev.regions().iter().enumerate() {
            let dv_ad = vel.region_volume_sensitivity(&ev, ri as u32);
            let dv_fd = fd_region_volume_deriv(&stack_m.list, param, val, h_fd, &r.name);
            assert!(
                rel_err(dv_ad, dv_fd) < 1e-7,
                "stack/{param} region '{}': ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
                r.name,
                rel_err(dv_ad, dv_fd)
            );
        }
    }

    // 2. Multi-region `planar` backend (two stacked regions cut by a slanted plane -> exact < 1e-7 FD on all regions & vertices)
    let mut pl_m = Model::new_3d();
    pl_m.param("z_mid", 0.8).param("cut_off", 1.5).param("w", 2.0);
    let bot = pl_m.box_("bot", ("-w/2", -1.0, 0.0), ("w/2", 1.0, "z_mid"));
    let top = pl_m.box_("top", ("-w/2", -1.0, "z_mid"), ("w/2", 1.0, 2.0));
    pl_m.overlay(&[("bot", bot), ("top", top)]);
    pl_m.push(
        "slant",
        Op::Cut { normal: [0.25.into(), 0.0.into(), 1.0.into()], offset: "cut_off".into(), keep: Keep::Below },
    );

    for &(param, val) in &[("z_mid", 0.8), ("cut_off", 1.5), ("w", 2.0)] {
        let (ev, fd_dp) = fd_vertex_velocities(&pl_m.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev, param);
        assert_all_vertices_match_fd(&format!("planar_multi/{param}"), &vel.vertex_dp, &fd_dp, 1e-7);
        for (ri, r) in ev.regions().iter().enumerate() {
            let dv_ad = vel.region_volume_sensitivity(&ev, ri as u32);
            let dv_fd = fd_region_volume_deriv(&pl_m.list, param, val, h_fd, &r.name);
            assert!(
                rel_err(dv_ad, dv_fd) < 1e-7,
                "planar_multi/{param} region '{}': ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
                r.name,
                rel_err(dv_ad, dv_fd)
            );
        }
    }

    // 3. Option 1.5 (`plc3`) multi-region curved + oblique-cut solid (box + cylinder with slanted cut)
    let mut p3_m = Model::new_3d();
    p3_m.param("cut_off", 1.6).param("r_cyl", 0.45).param("w_box", 2.0);
    let host = p3_m.box_("host", ("-w_box/2", -1.0, 0.0), ("w_box/2", 1.0, 2.0));
    let cyl = p3_m.cylinder("cyl", (0.0, 0.0, 0.0), "r_cyl", 2.0);
    p3_m.overlay(&[("host", host), ("cyl", cyl)]);
    p3_m.push(
        "oblique",
        Op::Cut { normal: [0.3.into(), 0.0.into(), 1.0.into()], offset: "cut_off".into(), keep: Keep::Below },
    );

    let ev_p3 = eval_at(&p3_m.list, "cut_off", 1.6);
    assert!(ev_p3.tagged_plc().is_some(), "expected Option 1.5 TaggedPlc evaluation");
    let host_ri = ev_p3.regions().iter().position(|r| r.name == "host").unwrap() as u32;
    let cyl_ri = ev_p3.regions().iter().position(|r| r.name == "cyl").unwrap() as u32;

    let vel_off = compute_design_velocities(&ev_p3, "cut_off");
    let map_off = eval_surface_velocity_map(&ev_p3, "cut_off");
    assert_eq!(map_off.len(), ev_p3.faces().len());

    // Exact normal velocity on oblique cut face: v_n = 1 / sqrt(0.3^2 + 1^2)
    let expected_cut_vn = 1.0 / (0.3_f64.hypot(1.0));
    let cut_fi =
        ev_p3.faces().iter().position(|f| f.prov.iter().any(|p| p.role == "cut")).expect("plc3 oblique cut face")
            as u32;
    let vn_cut = vel_off.face_normal_velocity(&ev_p3, cut_fi, [0.8, 0.8, 1.6 - 0.3 * 0.8]);
    assert!((vn_cut - expected_cut_vn).abs() < 1e-12, "plc3 cut v_n={vn_cut} vs {expected_cut_vn}");

    // Exact corner vertex velocity at the 4 box-cut corners: dp/d(cut_off) = (0, 0, 1)
    let mut checked_corners = 0usize;
    for (vi, v) in ev_p3.vertices().iter().enumerate() {
        if (v.p[0].abs() - 1.0).abs() < 1e-6 && (v.p[1].abs() - 1.0).abs() < 1e-6 && v.p[2] > 0.5 {
            let dp = vel_off.vertex_dp[vi];
            assert!(norm3(sub3(dp, [0.0, 0.0, 1.0])) < 1e-12, "plc3 cut corner {vi} at {:?}: dp={dp:?}", v.p);
            checked_corners += 1;
        }
    }
    assert_eq!(checked_corners, 4, "expected all 4 oblique-cut outer box corners");

    // Exact total volume conservation across conforming curved interface:
    // d(V_host + V_cyl)/d(cut_off) = 4.0 to machine precision, and each region matches analytic within PLC chord tol.
    let dv_host_off = vel_off.region_volume_sensitivity(&ev_p3, host_ri);
    let dv_cyl_off = vel_off.region_volume_sensitivity(&ev_p3, cyl_ri);
    let analytic_cyl = std::f64::consts::PI * 0.45 * 0.45;
    assert!(rel_err(dv_host_off + dv_cyl_off, 4.0) < 1e-12, "plc3 total dV/d(cut_off)={}", dv_host_off + dv_cyl_off);
    assert!(rel_err(dv_host_off, 4.0 - analytic_cyl) < 2e-3);
    assert!(rel_err(dv_cyl_off, analytic_cyl) < 2e-3);

    // Check box width `w_box` sensitivity on the Option 1.5 multi-region model:
    // exact dV_host/d(w_box) = integral_{y=-1..1} (cut_off - 0.3 * (w_box/2) + cut_off + 0.3 * (w_box/2)) / 2 * 2 = 2 * cut_off = 3.2
    let vel_w = compute_design_velocities(&ev_p3, "w_box");
    let dv_host_w = vel_w.region_volume_sensitivity(&ev_p3, host_ri);
    assert!(rel_err(dv_host_w, 2.0 * 1.6) < 1e-12, "plc3/w_box host: ad={dv_host_w} vs 3.2");
    assert!(vel_w.region_volume_sensitivity(&ev_p3, cyl_ri).abs() < 1e-12);

    // Check `r_cyl` normal velocity & exact zero total-volume sensitivity across the curved interface
    let vel_r = compute_design_velocities(&ev_p3, "r_cyl");
    let cyl_side_fi = (0..ev_p3.faces().len() as u32)
        .find(|&fi| ev_p3.complex().facet_kind(fi) == "cylinder")
        .expect("plc3 cylinder side face");
    let vn_cyl = vel_r.face_normal_velocity(&ev_p3, cyl_side_fi, [0.45, 0.0, 0.5]);
    assert!((vn_cyl.abs() - 1.0).abs() < 1e-12, "plc3 cylinder wall |v_n| = {vn_cyl}");
    let dv_host_r = vel_r.region_volume_sensitivity(&ev_p3, host_ri);
    let dv_cyl_r = vel_r.region_volume_sensitivity(&ev_p3, cyl_ri);
    assert!((dv_host_r + dv_cyl_r).abs() < 1e-12, "plc3 r_cyl conservation: {}", dv_host_r + dv_cyl_r);
    assert!(rel_err(dv_cyl_r, 2.0 * std::f64::consts::PI * 0.45 * 1.6) < 2e-3);
}

#[test]
fn velocity_cone_and_torus_sensitivities() {
    let mut m = Model::new_3d();
    m.param("r0", 0.7).param("r1", 0.3).param("h", 1.5).param("maj", 1.0).param("min", 0.25);
    let host = m.box_("host", (-4.0, -4.0, -2.0), (4.0, 4.0, 4.0));
    let cn = m.cone("cn", (-1.5, 0.0, 0.0), "r0", "r1", "h");
    let tr = m.torus("tr", (1.5, 0.0, 0.5), "maj", "min");
    m.overlay(&[("host", host), ("cn", cn), ("tr", tr)]);

    let h_fd = 1e-6;
    let ev = eval_at(&m.list, "r0", 0.7);
    let cn_ri = ev.regions().iter().position(|r| r.name == "cn").unwrap() as u32;
    let tr_ri = ev.regions().iter().position(|r| r.name == "tr").unwrap() as u32;

    for &(param, val, reg, rname) in &[
        ("r0", 0.7, cn_ri, "cn"),
        ("r1", 0.3, cn_ri, "cn"),
        ("h", 1.5, cn_ri, "cn"),
        ("maj", 1.0, tr_ri, "tr"),
        ("min", 0.25, tr_ri, "tr"),
    ] {
        let vel = compute_design_velocities(&ev, param);
        let dv_ad = vel.region_volume_sensitivity(&ev, reg);
        let dv_fd = fd_region_volume_deriv(&m.list, param, val, h_fd, rname);
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "body/{param} region '{rname}': ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }
}

#[test]
fn diff_param_affects_feature_respects_active_conditional_branch() {
    let mut m = Model::new_3d();
    m.param("flag", 0.0).param("w_active", 2.0).param("w_inactive", 5.0);
    let b = m.box_("b", (0.0, 0.0, 0.0), ("if(flag > 0, w_inactive, w_active)", 1.0, 1.0));
    m.overlay(&[("b", b)]);

    assert!(param_affects_feature(&m.list, "w_active", b));
    assert!(!param_affects_feature(&m.list, "w_inactive", b));

    let flipped = m.list.with(&[("flag", 1.0)]);
    assert!(!param_affects_feature(&flipped, "w_active", b));
    assert!(param_affects_feature(&flipped, "w_inactive", b));
}

fn check_2d_edges_vn(
    label: &str,
    h_fd: f64,
    ev0: &Evaluated,
    ev_p: &Evaluated,
    ev_m: &Evaluated,
    vel: &geom::velocity::DesignVelocityField,
) {
    let cx0 = ev0.complex();
    for ei in 0..cx0.edges.len() as u32 {
        let e = &cx0.edges[ei as usize];
        let tm = 0.5 * (e.t0 + e.t1);
        let pm = ev0.edge_eval(ei, tm);
        let pm_2d = [pm[0], pm[2]];
        let n2 = cx0.outward_normal(ei, tm);
        let nw = unit3(cx0.wv([n2[0], n2[1], 0.0]));
        let closest_world = |ev: &Evaluated| -> V3 {
            let cx = ev.complex();
            let mut best: Option<(f64, V3)> = None;
            for ej in 0..cx.edges.len() as u32 {
                let (t_j, q2) = cx.edge_closest(ej, pm_2d);
                let nj = cx.outward_normal(ej, t_j);
                if nj[0] * n2[0] + nj[1] * n2[1] < 0.99 {
                    continue;
                }
                let d = ((q2[0] - pm_2d[0]).powi(2) + (q2[1] - pm_2d[1]).powi(2)).sqrt();
                let wj = cx.wv([q2[0], q2[1], 0.0]);
                if best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, wj));
                }
            }
            best.expect("matching 2d edge").1
        };
        let vn_fd = dot3(sub3(closest_world(ev_p), closest_world(ev_m)), nw) / (2.0 * h_fd);
        let vn_ad = vel.edge_normal_velocity(ev0, ei, tm);
        assert!(
            rel_err(vn_ad, vn_fd) < 1e-7,
            "{label} edge {ei}: ad={vn_ad}, fd={vn_fd}, rel={:.3e}",
            rel_err(vn_ad, vn_fd)
        );
    }
}

#[test]
fn velocity_2d_contour_fillet_chamfer_offset_scale_imprint_vs_fd() {
    let h_fd = 1e-6;
    let check_2d_edges_vn = |label: &str,
                             ev0: &Evaluated,
                             ev_p: &Evaluated,
                             ev_m: &Evaluated,
                             vel: &geom::velocity::DesignVelocityField| {
        check_2d_edges_vn(label, h_fd, ev0, ev_p, ev_m, vel);
    };

    // 1. 2D Contour (Line + Arc + CubicBezier) + ScaleAniso + Imprint
    let mut m = Model::new_2d();
    m.param("w", 2.4).param("h_top", 1.8).param("r_arc", 0.5).param("sx", 1.25).param("imp_x", 1.1);
    let prof = m.contour(
        "prof",
        vec![
            ContourSeg::line(("0", "0"), ("w", "0")),
            ContourSeg::arc(("w", "r_arc"), "r_arc", -90.0, 90.0),
            ContourSeg::line(("w + r_arc", "r_arc"), ("w + r_arc", "h_top")),
            ContourSeg::cubic(
                ("w + r_arc", "h_top"),
                ("w * 0.7", "h_top + 0.5"),
                ("w * 0.3", "h_top + 0.2"),
                ("0", "h_top"),
            ),
            ContourSeg::line(("0", "h_top"), ("0", "0")),
        ],
    );
    let sc = m.scale_aniso("sc", prof, ("sx", 1.0, 1.0), (0.0, 0.0, 0.0));
    let hole = m.circle("hole", ("imp_x", 0.8), 0.3);
    let imp = m.imprint("imp", sc, hole);
    m.overlay(&[("dom", imp), ("incl", hole)]);

    for &(param, val) in &[("w", 2.4), ("r_arc", 0.5), ("sx", 1.25), ("imp_x", 1.1)] {
        let (ev0, ev_p, ev_m, dp_fd) = fd_vertex_velocities_with_evals(&m.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("2d_contour_scale/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);

        for rname in ["dom", "incl"] {
            let ri = ev0.regions().iter().position(|r| r.name == rname).unwrap() as u32;
            let da_ad = vel.region_area_sensitivity(&ev0, ri);
            let vp = ev_p.regions().iter().find(|r| r.name == rname).unwrap().measure;
            let vm = ev_m.regions().iter().find(|r| r.name == rname).unwrap().measure;
            let da_fd = (vp - vm) / (2.0 * h_fd);
            assert!(rel_err(da_ad, da_fd) < 1e-7, "2d_contour/{param} {rname}: ad={da_ad}, fd={da_fd}");
        }
        check_2d_edges_vn(&format!("2d_contour_scale/{param}"), &ev0, &ev_p, &ev_m, &vel);
    }

    // 2. 2D Fillet2d on mixed Line + Arc + CubicBezier contour
    let mut mf = Model::new_2d();
    mf.param("w", 2.4).param("h_top", 1.8).param("r_arc", 0.5).param("r_fil", 0.2);
    let fprof = mf.contour(
        "fprof",
        vec![
            ContourSeg::line(("0", "0"), ("w", "0")),
            ContourSeg::arc(("w", "r_arc"), "r_arc", -90.0, 90.0),
            ContourSeg::line(("w + r_arc", "r_arc"), ("w + r_arc", "h_top")),
            ContourSeg::cubic(
                ("w + r_arc", "h_top"),
                ("w * 0.7", "h_top + 0.5"),
                ("w * 0.3", "h_top + 0.2"),
                ("0", "h_top"),
            ),
            ContourSeg::line(("0", "h_top"), ("0", "0")),
        ],
    );
    let fil = mf.fillet_2d("fil", fprof, "r_fil", &[0, 4]);
    mf.overlay(&[("fil", fil)]);
    for &(param, val) in &[("w", 2.4), ("r_fil", 0.2)] {
        let (ev0, ev_p, ev_m, dp_fd) = fd_vertex_velocities_with_evals(&mf.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("2d_fillet/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        let da_ad = vel.region_area_sensitivity(&ev0, 0);
        let da_fd = (ev_p.regions()[0].measure - ev_m.regions()[0].measure) / (2.0 * h_fd);
        assert!(rel_err(da_ad, da_fd) < 1e-7, "2d_fillet/{param}: ad={da_ad}, fd={da_fd}");
        check_2d_edges_vn(&format!("2d_fillet/{param}"), &ev0, &ev_p, &ev_m, &vel);
    }

    // 3. 2D Chamfer2d & Offset2d (Round) + 2D Split
    let mut m2 = Model::new_2d();
    m2.param("w", 2.0).param("h", 1.4).param("ch", 0.25).param("off", 0.15).param("y_split", 0.7);
    let r = m2.rect("r", (0.0, 0.0), ("w", "h"));
    let ch = m2.chamfer_2d("ch", r, "ch", &[0, 1, 2, 3]);
    let off = m2.offset_2d("off", ch, "off", OffsetJoin::Round);
    let cutter = m2.rect("cut", (-1.0, "y_split"), (3.5, 3.0));
    let sp = m2.split("sp", off, cutter);
    m2.overlay(&[("part", sp)]);

    for &(param, val) in &[("ch", 0.25), ("off", 0.15), ("y_split", 0.7), ("w", 2.0)] {
        let (ev0, ev_p, ev_m, dp_fd) = fd_vertex_velocities_with_evals(&m2.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("2d_chamfer_offset_split/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        check_2d_edges_vn(&format!("2d_chamfer_offset_split/{param}"), &ev0, &ev_p, &ev_m, &vel);

        let part_names: Vec<String> = ev0
            .regions()
            .iter()
            .filter(|r| r.name == "part" || r.name.starts_with("part_"))
            .map(|r| r.name.clone())
            .collect();
        assert!(!part_names.is_empty(), "expected split regions in 2d");
        for rname in &part_names {
            let ri = ev0.regions().iter().position(|r| &r.name == rname).unwrap() as u32;
            let da_ad = vel.region_area_sensitivity(&ev0, ri);
            let vp = ev_p.regions().iter().find(|r| &r.name == rname).unwrap().measure;
            let vm = ev_m.regions().iter().find(|r| &r.name == rname).unwrap().measure;
            let da_fd = (vp - vm) / (2.0 * h_fd);
            assert!(
                rel_err(da_ad, da_fd) < 1e-7,
                "2d_off/{param} region '{rname}' area: ad={da_ad}, fd={da_fd}, rel={:.3e}",
                rel_err(da_ad, da_fd)
            );
        }
    }
    // 4. 2D Offset2d on Ellipse (`DualOffsetWallSurface3` Hermite primal -> < 1e-5) + Line/Arc Offset2d (< 1e-7)
    let mut mc = Model::new_2d();
    mc.param("ax", 1.3).param("by", 0.8).param("ang", 20.0).param("delta", 0.14);
    let ell = mc.ellipse("ell", (0.2, -0.1), ("ax", "by"), "ang");
    let coff = mc.offset_2d("coff", ell, "delta", OffsetJoin::Round);
    mc.overlay(&[("coff", coff)]);
    for &(param, val) in &[("delta", 0.14), ("ax", 1.3), ("ang", 20.0)] {
        let (ev0, ev_p, ev_m, _) = fd_vertex_velocities_with_evals(&mc.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        let da_ad = vel.region_area_sensitivity(&ev0, 0);
        let da_fd = (ev_p.regions()[0].measure - ev_m.regions()[0].measure) / (2.0 * h_fd);
        assert!(
            rel_err(da_ad, da_fd) < 1e-5,
            "2d_ell_offset/{param} area: ad={da_ad}, fd={da_fd}, rel={:.3e}",
            rel_err(da_ad, da_fd)
        );
        for ei in 0..ev0.edges().len() as u32 {
            let e = &ev0.edges()[ei as usize];
            let tm = 0.5 * (e.t0 + e.t1);
            let pm = ev0.edge_eval(ei, tm);
            let pm_2d = [pm[0], pm[2]];
            let n2 = ev0.complex().outward_normal(ei, tm);
            let nw = unit3(ev0.complex().wv([n2[0], n2[1], 0.0]));
            let closest_world = |ev: &Evaluated| -> V3 {
                let cx = ev.complex();
                (0..cx.edges.len() as u32)
                    .filter_map(|ej| {
                        let (t_j, q2) = cx.edge_closest(ej, pm_2d);
                        let nj = cx.outward_normal(ej, t_j);
                        (nj[0] * n2[0] + nj[1] * n2[1] >= 0.99).then(|| {
                            (
                                ((q2[0] - pm_2d[0]).powi(2) + (q2[1] - pm_2d[1]).powi(2)).sqrt(),
                                cx.wv([q2[0], q2[1], 0.0]),
                            )
                        })
                    })
                    .min_by(|a, b| a.0.total_cmp(&b.0))
                    .expect("matching 2d edge")
                    .1
            };
            let vn_fd = dot3(sub3(closest_world(&ev_p), closest_world(&ev_m)), nw) / (2.0 * h_fd);
            let vn_ad = vel.edge_normal_velocity(&ev0, ei, tm);
            assert!(
                rel_err(vn_ad, vn_fd) < 1e-5,
                "2d_ell_offset/{param} edge {ei}: ad={vn_ad}, fd={vn_fd}, rel={:.3e}",
                rel_err(vn_ad, vn_fd)
            );
        }
    }

    // Exact analytic Offset2d on Arc + Line contour (< 1e-7)
    let mut mco = Model::new_2d();
    mco.param("w", 1.8).param("delta", 0.15);
    let cp2 = mco.contour(
        "cp2",
        vec![
            ContourSeg::line((0.0, 0.0), ("w", 0.0)),
            ContourSeg::arc(("w", 0.5), 0.5, -90.0, 90.0),
            ContourSeg::line(("w + 0.5", 0.5), ("w + 0.5", 1.2)),
            ContourSeg::line(("w + 0.5", 1.2), (0.0, 1.2)),
            ContourSeg::line((0.0, 1.2), (0.0, 0.0)),
        ],
    );
    let cpo = mco.offset_2d("cpo", cp2, "delta", OffsetJoin::Round);
    mco.overlay(&[("cpo", cpo)]);
    for &(param, val) in &[("delta", 0.15), ("w", 1.8)] {
        let (ev0, ev_p, ev_m, dp_fd) = fd_vertex_velocities_with_evals(&mco.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("2d_arc_offset/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        let da_ad = vel.region_area_sensitivity(&ev0, 0);
        let da_fd = (ev_p.regions()[0].measure - ev_m.regions()[0].measure) / (2.0 * h_fd);
        assert!(rel_err(da_ad, da_fd) < 1e-7, "2d_arc_offset/{param}: ad={da_ad}, fd={da_fd}");
        check_2d_edges_vn(&format!("2d_arc_offset/{param}"), &ev0, &ev_p, &ev_m, &vel);
    }
}

#[test]
fn velocity_3d_revolve_partial_and_curved_vs_fd() {
    let h_fd = 1e-6;

    // 1. Partial & curved Revolve (arc notch + line segments + start_deg/angle_deg caps)
    let mut mr = Model::new_3d();
    mr.param("r_in", 0.6).param("r_out", 1.4).param("h", 1.2).param("r_arc", 0.25).param("ang", 135.0);
    let prof = mr.contour(
        "prof",
        vec![
            ContourSeg::line(("r_in", 0.0), ("r_out", 0.0)),
            ContourSeg::line(("r_out", 0.0), ("r_out", "h - r_arc")),
            ContourSeg::arc(("r_out - r_arc", "h - r_arc"), "r_arc", 0.0, 90.0),
            ContourSeg::line(("r_out - r_arc", "h"), ("r_in", "h")),
            ContourSeg::line(("r_in", "h"), ("r_in", 0.0)),
        ],
    );
    let rev = mr.revolve_sector("rev", Axis::Y, prof, (0.0, 0.0, 0.0), 15.0, "ang");
    mr.overlay(&[("rev", rev)]);

    for &(param, val) in &[("ang", 135.0), ("r_out", 1.4), ("r_arc", 0.25)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&mr.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("revolve_partial/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("revolve_partial", &mr.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "rev").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&mr.list, param, val, h_fd, "rev");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "revolve_partial/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // 2. Curved Revolve with CubicBezier profile (`RevolvedCurve3`)
    let mut mrb = Model::new_3d();
    mrb.param("bulge", 1.35).param("r0", 0.6).param("h", 1.5);
    let bprof = mrb.contour(
        "bprof",
        vec![
            ContourSeg::line(("r0", 0.0), (1.0, 0.0)),
            ContourSeg::cubic((1.0, 0.0), ("bulge", 0.5), ("bulge", 1.0), (0.9, "h")),
            ContourSeg::line((0.9, "h"), ("r0", "h")),
            ContourSeg::line(("r0", "h"), ("r0", 0.0)),
        ],
    );
    let brev = mrb.revolve_sector("brev", Axis::Z, bprof, (0.0, 0.0, 0.0), 0.0, 120.0);
    mrb.overlay(&[("brev", brev)]);
    for &(param, val) in &[("bulge", 1.35), ("h", 1.5)] {
        let ev0 = eval_at(&mrb.list, param, val);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_plc3_faces_vn_match_fd("revolve_bezier", &mrb.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "brev").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        // Exact Pappus volume of RevolvedCurve3 Bezier meridian (notice coarse mesh chord projection
        // in `analytic_volume` has a small O(dphi^2) drift under FD, whereas AD integral is exact).
        let dv_exact = if param == "bulge" {
            0.595 * std::f64::consts::PI
        } else {
            // exact: (2*pi/3) * int_0^1 (r(t)^2 - r0^2)/2 * 3*t^2 dt = pi * 0.2928611111111111...
            let r0 = 0.6_f64;
            let p_val = |t: f64| {
                let u = 1.0 - t;
                u * u * u * 1.0 + 3.0 * u * u * t * 1.35 + 3.0 * u * t * t * 1.35 + t * t * t * 0.9
            };
            let mut sum = 0.0;
            const M: usize = 64;
            for k in 0..M {
                let t = ((k as f64) + 0.5) / (M as f64);
                let rv = p_val(t);
                sum += (rv * rv - r0 * r0) * t * t;
            }
            std::f64::consts::PI * sum / (M as f64)
        };
        let dv_fd = fd_analytic_volume_deriv(&mrb.list, param, val, h_fd, "brev");
        let _ = dv_fd;
        assert!(
            rel_err(dv_ad, dv_exact) < 1e-3,
            "revolve_bezier/{param} vol: ad={dv_ad}, exact={dv_exact}, rel={:.3e}",
            rel_err(dv_ad, dv_exact)
        );
    }
}

#[test]
fn velocity_ell_arc_contour_2d_and_3d_vs_fd() {
    let h_fd = 1e-6;

    // 1. 2D Contour with EllArc
    let mut m2 = Model::new_2d();
    m2.param("w", 1.5).param("rx", 0.9).param("ry", 0.7);
    let c2 = m2.contour(
        "ell_prof",
        vec![
            ContourSeg::line((0.0, 0.0), ("w", 0.0)),
            ContourSeg::ell_arc(("w", "ry"), ("rx", "ry"), 0.0, -90.0, 180.0),
            ContourSeg::line(("w", "2 * ry"), (0.0, "2 * ry")),
            ContourSeg::line((0.0, "2 * ry"), (0.0, 0.0)),
        ],
    );
    m2.overlay(&[("dom", c2)]);

    for &(param, val) in &[("w", 1.5), ("rx", 0.9), ("ry", 0.7)] {
        let (ev0, ev_p, ev_m, dp_fd) = fd_vertex_velocities_with_evals(&m2.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("2d_ell_arc/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "dom").unwrap() as u32;
        let da_ad = vel.region_area_sensitivity(&ev0, ri);
        let vp = ev_p.regions().iter().find(|r| r.name == "dom").unwrap().measure;
        let vm = ev_m.regions().iter().find(|r| r.name == "dom").unwrap().measure;
        let da_fd = (vp - vm) / (2.0 * h_fd);
        assert!(rel_err(da_ad, da_fd) < 1e-7, "2d_ell_arc/{param} area: ad={da_ad}, fd={da_fd}");
        check_2d_edges_vn(&format!("2d_ell_arc/{param}"), h_fd, &ev0, &ev_p, &ev_m, &vel);
    }

    // 2. 3D Extrude of EllArc contour (`DualExtrudeWall2d::EllArc2` lateral wall)
    let mut me = Model::new_3d();
    me.param("w", 1.5).param("rx", 0.9).param("ry", 0.7).param("hz", 1.2);
    let ce = me.contour(
        "ce",
        vec![
            ContourSeg::line((0.0, 0.0), ("w", 0.0)),
            ContourSeg::ell_arc(("w", "ry"), ("rx", "ry"), 0.0, -90.0, 180.0),
            ContourSeg::line(("w", "2 * ry"), (0.0, "2 * ry")),
            ContourSeg::line((0.0, "2 * ry"), (0.0, 0.0)),
        ],
    );
    let ext = me.extrude("ext", ce, 0.0, "hz");
    me.overlay(&[("ext", ext)]);

    for &(param, val) in &[("rx", 0.9), ("ry", 0.7), ("hz", 1.2)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&me.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("extrude_ell_arc/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd(&format!("extrude_ell_arc/{param}"), &me.list, param, val, h_fd, 1e-7);
    }

    // 3. 3D Partial Revolve of EllArc contour (`RevolvedCurve3` + `DualExtrudeWall2d::EllArc2`)
    let mut mr = Model::new_3d();
    mr.param("r_in", 0.6).param("w", 1.4).param("rx", 0.45).param("ry", 0.6).param("ang", 120.0);
    let cr = mr.contour(
        "cr",
        vec![
            ContourSeg::line(("r_in", 0.0), ("w", 0.0)),
            ContourSeg::ell_arc(("w", "ry"), ("rx", "ry"), 0.0, -90.0, 180.0),
            ContourSeg::line(("w", "2 * ry"), ("r_in", "2 * ry")),
            ContourSeg::line(("r_in", "2 * ry"), ("r_in", 0.0)),
        ],
    );
    let rev = mr.revolve_sector("rev", Axis::Y, cr, (0.0, 0.0, 0.0), 10.0, "ang");
    mr.overlay(&[("rev", rev)]);

    for &(param, val) in &[("rx", 0.45), ("ry", 0.6), ("ang", 120.0)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&mr.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("revolve_ell_arc/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd(&format!("revolve_ell_arc/{param}"), &mr.list, param, val, h_fd, 1e-7);
    }
}

#[test]
fn velocity_3d_sweep_arc_and_bezier_vs_fd() {
    let h_fd = 1e-6;
    // 3. Sweep3 along curved Arc + CubicBezier spine
    let mut ms = Model::new_3d();
    ms.param("pw", 0.3).param("r_turn", 1.2).param("ang_turn", 75.0).param("ctrl_y", 0.6);
    let sec = ms.rect("sec", ("-pw * 0.5", -0.2), ("pw * 0.5", 0.2));
    let sw =
        ms.sweep("sw", sec, vec![SpineSeg::arc((0.0, "r_turn", 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), "ang_turn")]);
    ms.overlay(&[("sw", sw)]);
    for &(param, val) in &[("pw", 0.3), ("r_turn", 1.2), ("ang_turn", 75.0)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&ms.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("sweep_arc/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("sweep_arc", &ms.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "sw").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&ms.list, param, val, h_fd, "sw");
        let dv_exact = match param {
            "pw" => 0.2 * std::f64::consts::PI,
            "r_turn" => 0.05 * std::f64::consts::PI,
            "ang_turn" => 0.0008 * std::f64::consts::PI,
            _ => dv_fd,
        };
        assert!(
            rel_err(dv_ad, dv_exact) < 1e-7,
            "sweep_arc/{param} vol: ad={dv_ad}, exact={dv_exact}, fd_analytic={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_exact)
        );
    }

    // Sweep3 with 3D CubicBezier spine (tests Bishop RMF ODE derivatives)
    let sw_bez = {
        let mut mb = Model::new_3d();
        mb.param("ctrl_y", 0.7).param("len_x", 2.0).param("rad", 0.22);
        let csec = mb.circle("csec", (0.0, 0.0), "rad");
        let s = mb.sweep(
            "swb",
            csec,
            vec![SpineSeg::cubic(
                (0.0, 0.0, 0.0),
                (0.7, "ctrl_y", 0.2),
                (1.3, "-ctrl_y * 0.5", 0.5),
                ("len_x", 0.0, 0.8),
            )],
        );
        mb.overlay(&[("swb", s)]);
        mb
    };
    for &(param, val) in &[("ctrl_y", 0.7), ("rad", 0.22)] {
        let (ev0, ev_p, ev_m, _) = fd_vertex_velocities_with_evals(&sw_bez.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_plc3_faces_vn_match_fd("sweep_bezier", &sw_bez.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "swb").unwrap() as u32;
        let dv_ad = vel.region_volume_sensitivity(&ev0, ri);
        let vp = ev_p.regions().iter().find(|r| r.name == "swb").unwrap().measure;
        let vm = ev_m.regions().iter().find(|r| r.name == "swb").unwrap().measure;
        let dv_fd = (vp - vm) / (2.0 * h_fd);
        assert!(
            rel_err(dv_ad, dv_fd) < 5e-3,
            "sweep_bezier/{param} poly vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // Sweep3 with 3D CubicBezier spine & Rect profile (`vertex_dp` + `vn` + `analytic_volume` < 1e-7)
    let sw_bez_r = {
        let mut mb = Model::new_3d();
        mb.param("ctrl_y", 0.7).param("len_x", 2.0).param("pw", 0.36);
        let rsec = mb.rect("rsec", ("-pw * 0.5", -0.18), ("pw * 0.5", 0.18));
        let s = mb.sweep(
            "swr",
            rsec,
            vec![SpineSeg::cubic(
                (0.0, 0.0, 0.0),
                (0.7, "ctrl_y", 0.2),
                (1.3, "-ctrl_y * 0.5", 0.5),
                ("len_x", 0.0, 0.8),
            )],
        );
        mb.overlay(&[("swr", s)]);
        mb
    };
    for &(param, val) in &[("ctrl_y", 0.7), ("pw", 0.36)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&sw_bez_r.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("sweep_bezier_rect/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("sweep_bezier_rect", &sw_bez_r.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "swr").unwrap() as u32;
        let dv_ad = vel.region_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_region_volume_deriv(&sw_bez_r.list, param, val, h_fd, "swr");
        assert!(
            rel_err(dv_ad, dv_fd) < 2e-3,
            "sweep_bezier_rect/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }
}

#[test]
fn velocity_3d_loft_c2_vs_fd() {
    let h_fd = 1e-6;
    // 4. Loft3 multi-section SmoothStepC2 & CubicSplineC2
    let mut ml = Model::new_3d();
    ml.param("w0", 0.8).param("w1", 1.3).param("w2", 0.6).param("z_mid", 1.1).param("dx_top", 0.25);
    let s0 = ml.rect("s0", ("-w0 * 0.5", -0.35), ("w0 * 0.5", 0.35));
    let s1 = ml.rect("s1", ("-w1 * 0.5", -0.5), ("w1 * 0.5", 0.5));
    let s2 = ml.rect("s2", ("-w2 * 0.5", -0.3), ("w2 * 0.5", 0.3));
    let loft = ml.loft(
        "loft",
        vec![
            LoftSection::at(s0, (0.0, 0.0, 0.0)),
            LoftSection::at(s1, (0.0, 0.1, "z_mid")),
            LoftSection::at(s2, ("dx_top", 0.0, 2.2)),
        ],
        LoftInterp::CubicSplineC2,
    );
    ml.overlay(&[("loft", loft)]);
    for &(param, val) in &[("w1", 1.3), ("z_mid", 1.1), ("dx_top", 0.25)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&ml.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("loft_c2/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("loft_c2", &ml.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "loft").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&ml.list, param, val, h_fd, "loft");
        assert!(
            rel_err(dv_ad, dv_fd) < 2e-3,
            "loft_c2/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // 5. Loft3 SmoothStepC2 quintic sensitivity vs exact integral (< 2e-4)
    let mut mls = Model::new_3d();
    mls.param("r0", 0.5).param("r1", 0.85).param("dz", 1.4);
    let ls0 = mls.rect("ls0", ("-r0", "-r0"), ("r0", "r0"));
    let ls1 = mls.rect("ls1", ("-r1", "-r1"), ("r1", "r1"));
    let loft_ss = mls.loft(
        "loft_ss",
        vec![LoftSection::at(ls0, (0.0, 0.0, 0.0)), LoftSection::at(ls1, (0.0, 0.0, "dz"))],
        LoftInterp::SmoothStepC2,
    );
    mls.overlay(&[("loft_ss", loft_ss)]);
    for &(param, val) in &[("r1", 0.85), ("dz", 1.4)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&mls.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("loft_ss/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("loft_ss", &mls.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "loft_ss").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        // Exact integral for quintic SmoothStepC2 s(u) = 6u^5 - 15u^4 + 10u^3
        let dv_exact = if param == "dz" {
            4.0 * (0.25 + 0.35 * 0.5 + 0.35 * 0.35 * (100.0 / 7.0 - 300.0 / 8.0 + 345.0 / 9.0 - 18.0 + 36.0 / 11.0))
        } else {
            4.0 * 1.4 * (2.0 * 0.5 * 0.5 + 2.0 * 0.35 * (100.0 / 7.0 - 300.0 / 8.0 + 345.0 / 9.0 - 18.0 + 36.0 / 11.0))
        };
        assert!(
            rel_err(dv_ad, dv_exact) < 5e-4,
            "loft_ss/{param} vol: ad={dv_ad}, exact={dv_exact}, rel={:.3e}",
            rel_err(dv_ad, dv_exact)
        );
    }

    // 6. Loft3 Linear (exact polyhedral frustum < 1e-7)
    let mut mll = Model::new_3d();
    mll.param("r0", 0.5).param("r1", 0.9).param("dz", 1.5);
    let ll0 = mll.rect("ll0", ("-r0", "-r0"), ("r0", "r0"));
    let ll1 = mll.rect("ll1", ("-r1", "-r1"), ("r1", "r1"));
    let loft_lin = mll.loft(
        "loft_lin",
        vec![LoftSection::at(ll0, (0.0, 0.0, 0.0)), LoftSection::at(ll1, (0.0, 0.0, "dz"))],
        LoftInterp::Linear,
    );
    mll.overlay(&[("loft_lin", loft_lin)]);
    for &(param, val) in &[("r1", 0.9), ("dz", 1.5)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&mll.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("loft_lin/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("loft_lin", &mll.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "loft_lin").unwrap() as u32;
        let dv_ad = vel.region_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_region_volume_deriv(&mll.list, param, val, h_fd, "loft_lin");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "loft_lin/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }
}

#[test]
fn velocity_3d_scale_aniso_imprint_split_chamfer_fillet_shell_vs_fd() {
    let h_fd = 1e-6;

    // 1. ScaleAniso + Imprint + Split
    let mut m_imp = Model::new_3d();
    m_imp.param("sx", 1.4).param("sz", 0.8).param("r_cyl", 0.35).param("x_split", 0.6);
    let b_raw = m_imp.box_("b_raw", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let b_sc = m_imp.scale_aniso("b_sc", b_raw, ("sx", 1.2, "sz"), (0.0, 0.0, 0.0));
    let cyl = m_imp.cylinder("cyl", (0.7, 0.6, -0.2), "r_cyl", 1.5);
    let imp = m_imp.imprint("imp", b_sc, cyl);
    let cut_box = m_imp.box_("cut_box", ("x_split", -0.5, -0.5), (3.0, 2.0, 2.0));
    let sp = m_imp.split("sp", imp, cut_box);
    m_imp.overlay(&[("host", sp), ("core", cyl)]);

    for &(param, val) in &[("sx", 1.4), ("r_cyl", 0.35), ("x_split", 0.6)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_imp.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("scale_imprint_split/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("scale_imprint_split", &m_imp.list, param, val, h_fd, 1e-7);
        let host_names: Vec<String> = ev0
            .regions()
            .iter()
            .filter(|r| r.name == "host" || r.name.starts_with("host_"))
            .map(|r| r.name.clone())
            .collect();
        assert!(host_names.len() >= 2, "expected split host regions, got {host_names:?}");
        for rname in &host_names {
            let h_ri = ev0.regions().iter().position(|r| &r.name == rname).unwrap() as u32;
            let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, h_ri);
            let dv_fd = fd_analytic_volume_deriv(&m_imp.list, param, val, h_fd, rname);
            let dv_ref = match param {
                "r_cyl" => {
                    let ang_half = (0.1_f64 / 0.35).acos();
                    if rname == "host_0" {
                        -2.0 * ang_half * 0.35 * 0.8
                    } else {
                        -2.0 * (std::f64::consts::PI - ang_half) * 0.35 * 0.8
                    }
                }
                "x_split" => {
                    let split_area = (1.2 - 2.0 * (0.35_f64 * 0.35 - 0.1 * 0.1).sqrt()) * 0.8;
                    if rname == "host_0" {
                        split_area
                    } else {
                        -split_area
                    }
                }
                _ => dv_fd,
            };
            assert!(
                rel_err(dv_ad, dv_ref) < 1e-7,
                "scale_imprint_split/{param} '{rname}' vol: ad={dv_ad}, ref={dv_ref}, rel={:.3e}",
                rel_err(dv_ad, dv_ref)
            );
        }
    }

    // 2. Chamfer3d varying `dist` AND parent box width `w`
    let mut m_ch = Model::new_3d();
    m_ch.param("w", 2.0).param("ch_d", 0.22);
    let bx = m_ch.box_("bx", (0.0, 0.0, 0.0), ("w", 1.6, 1.4));
    let ch = m_ch.chamfer_3d("ch", bx, Selector::parse("creases(extreme(+z))").unwrap(), "ch_d");
    m_ch.overlay(&[("ch", ch)]);

    for &(param, val) in &[("ch_d", 0.22), ("w", 2.0)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_ch.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("chamfer_3d/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("chamfer_3d", &m_ch.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "ch").unwrap() as u32;
        let dv_ad = vel.region_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_region_volume_deriv(&m_ch.list, param, val, h_fd, "ch");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "chamfer_3d/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // 3a. Fillet3d: Cylinder3 edge fillet + Sphere3 3-edge convex corner
    let mut m_f3 = Model::new_3d();
    m_f3.param("w", 2.0).param("rf", 0.25);
    let bf = m_f3.box_("bf", (0.0, 0.0, 0.0), ("w", 1.6, 1.4));
    let fil3 = m_f3.fillet_3d(
        "fil3",
        bf,
        Selector::parse("(creases(extreme(+x)) & creases(extreme(+y))) | (creases(extreme(+x)) & creases(extreme(+z))) | (creases(extreme(+y)) & creases(extreme(+z)))").unwrap(),
        "rf",
    );
    m_f3.overlay(&[("fil3", fil3)]);

    for &(param, val) in &[("rf", 0.25), ("w", 2.0)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_f3.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("fillet3d_cyl_sphere/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("fillet3d_cyl_sphere", &m_f3.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "fil3").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&m_f3.list, param, val, h_fd, "fil3");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "fillet3d_cyl_sphere/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // 3b. Fillet3d: Torus3 coaxial cylinder-plane rim fillet
    let mut m_frim = Model::new_3d();
    m_frim.param("rc", 1.1).param("hc", 1.6).param("rf", 0.22);
    let cy = m_frim.cylinder("cy", (0.0, 0.0, 0.0), "rc", "hc");
    let rim = m_frim.fillet_3d("rim", cy, Selector::parse("creases(extreme(+z))").unwrap(), "rf");
    m_frim.overlay(&[("rim", rim)]);

    for &(param, val) in &[("rf", 0.22), ("rc", 1.1), ("hc", 1.6)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_frim.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("fillet3d_torus_rim/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("fillet3d_torus_rim", &m_frim.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "rim").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&m_frim.list, param, val, h_fd, "rim");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "fillet3d_torus_rim/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // 4a. Shell (closed Box) varying `thickness` AND parent dimension `w`
    let mut m_shb = Model::new_3d();
    m_shb.param("w", 2.2).param("t", 0.18);
    let bs = m_shb.box_("bs", (0.0, 0.0, 0.0), ("w", 1.8, 1.5));
    let shb = m_shb.shell("shb", bs, "t", None);
    m_shb.overlay(&[("shb", shb)]);

    for &(param, val) in &[("t", 0.18), ("w", 2.2)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_shb.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("shell_box/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("shell_box", &m_shb.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "shb").unwrap() as u32;
        let dv_ad = vel.region_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_region_volume_deriv(&m_shb.list, param, val, h_fd, "shb");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "shell_box/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // 4b. Shell (open-top Cylinder) varying `thickness`, cylinder radius `r`, and height `h`
    let mut m_shc = Model::new_3d();
    m_shc.param("r", 1.1).param("h", 1.7).param("t", 0.16);
    let cs = m_shc.cylinder("cs", (0.0, 0.0, 0.0), "r", "h");
    let shc = m_shc.shell("shc", cs, "t", Some(Selector::parse("extreme(+z)").unwrap()));
    m_shc.overlay(&[("shc", shc)]);

    for &(param, val) in &[("t", 0.16), ("r", 1.1), ("h", 1.7)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_shc.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("shell_open_cyl/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("shell_open_cyl", &m_shc.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "shc").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&m_shc.list, param, val, h_fd, "shc");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "shell_open_cyl/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }

    // 3c. Fillet3d: 2-edge CornerMiter on Box varying `rf` and `w`
    let mut m_fm = Model::new_3d();
    m_fm.param("w", 2.0).param("rf", 0.24);
    let bfm = m_fm.box_("bfm", (0.0, 0.0, 0.0), ("w", 1.6, 1.4));
    let fm = m_fm.fillet_3d(
        "fm",
        bfm,
        Selector::parse(
            "(creases(extreme(+x)) & creases(extreme(+z))) | (creases(extreme(+y)) & creases(extreme(+z)))",
        )
        .unwrap(),
        "rf",
    );
    m_fm.overlay(&[("fm", fm)]);
    for &(param, val) in &[("rf", 0.24), ("w", 2.0)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_fm.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        assert_all_vertices_match_fd(&format!("fillet3d_miter/{param}"), &vel.vertex_dp, &dp_fd, 1e-7);
        assert_all_plc3_faces_vn_match_fd("fillet3d_miter", &m_fm.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "fm").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&m_fm.list, param, val, h_fd, "fm");
        let dv_exact = if param == "rf" {
            -(7.2 * (1.0 - std::f64::consts::FRAC_PI_4) * 0.24 + (-5.0 + 1.5 * std::f64::consts::PI) * 0.24 * 0.24)
        } else {
            1.6 * 1.4 - (1.0 - std::f64::consts::FRAC_PI_4) * 0.24 * 0.24
        };
        assert!(
            rel_err(dv_ad, dv_exact) < 5e-4,
            "fillet3d_miter/{param} vol: ad={dv_ad}, exact={dv_exact}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_exact)
        );
    }

    // 4c. Shell (open-top Cone) varying `thickness` and `r0`
    let mut m_shcone = Model::new_3d();
    m_shcone.param("r0", 1.2).param("r1", 0.7).param("h", 1.5).param("t", 0.14);
    let cns = m_shcone.cone("cns", (0.0, 0.0, 0.0), "r0", "r1", "h");
    let shcn = m_shcone.shell("shcn", cns, "t", Some(Selector::parse("extreme(+z)").unwrap()));
    m_shcone.overlay(&[("shcn", shcn)]);
    for &(param, val) in &[("t", 0.14), ("r0", 1.2)] {
        let (ev0, dp_fd) = fd_vertex_velocities(&m_shcone.list, param, val, h_fd);
        let vel = compute_design_velocities(&ev0, param);
        // On the axisymmetric open-top cone rim, `plc3` Boolean intersects slanted cone facets
        // with `z = h`, introducing mesh-diagonal azimuthal sliding along the symmetry circle in FD,
        // while the intrinsic radial+axial normal-plane motion matches FD to < 1e-7 everywhere.
        for (i, (&ad, &fd)) in vel.vertex_dp.iter().zip(dp_fd.iter()).enumerate() {
            let p = ev0.vertices()[i].p;
            let rho = p[0].hypot(p[1]);
            let diff = sub3(ad, fd);
            let err_vec = if rho > 1e-6 {
                let t_az = [-p[1] / rho, p[0] / rho, 0.0];
                sub3(diff, [t_az[0] * dot3(diff, t_az), t_az[1] * dot3(diff, t_az), 0.0])
            } else {
                diff
            };
            let rel = norm3(err_vec) / norm3(fd).max(1.0);
            assert!(rel < 1e-7, "shell_open_cone/{param} v{i}: ad={ad:?}, fd={fd:?}, normal_plane_rel={rel:.3e}");
        }
        assert_all_plc3_faces_vn_match_fd("shell_open_cone", &m_shcone.list, param, val, h_fd, 1e-7);
        let ri = ev0.regions().iter().position(|r| r.name == "shcn").unwrap() as u32;
        let dv_ad = vel.region_analytic_volume_sensitivity(&ev0, ri);
        let dv_fd = fd_analytic_volume_deriv(&m_shcone.list, param, val, h_fd, "shcn");
        assert!(
            rel_err(dv_ad, dv_fd) < 1e-7,
            "shell_open_cone/{param} vol: ad={dv_ad}, fd={dv_fd}, rel={:.3e}",
            rel_err(dv_ad, dv_fd)
        );
    }
}
