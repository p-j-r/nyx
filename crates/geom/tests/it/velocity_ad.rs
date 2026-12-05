// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Phase 3 Track 3B tests: extended `expr.rs` math/conditionals/AST cache/`Dual`,
//! post-construction analytic boundary design velocities (`velocity.rs`), and `diff.rs` integration.

use geom::diff::{diff, param_affects_feature, param_sensitivities, ChangeKind};
use geom::eval::{Evaluated, Evaluator, Tier};
use geom::expr::{
    ast_cache_hits, cached_ast_count, eval_text, eval_text_dual, free_vars, is_ast_cached, Dual, Env, Expr,
};
use geom::math::{norm3, sub3, V3};
use geom::model::{Axis, FeatureList, Keep, Model, Op, TStep};
use geom::velocity::{compute_design_velocities, eval_surface_velocity_map};

fn rel_err(got: f64, expected: f64) -> f64 {
    (got - expected).abs() / expected.abs().max(1.0)
}

fn eval_at(list: &FeatureList, param: &str, val: f64) -> Evaluated {
    let mut ev = Evaluator::new();
    ev.eval(&list.with(&[(param, val)]), Tier::Complex).expect("model eval")
}

/// Match each vertex of `ev0` to its closest counterpart in `ev_pert` (nearest vertex under small `h`),
/// and compute central finite-difference velocity `(p(theta + h) - p(theta - h)) / (2 * h)`.
fn fd_vertex_velocities(list: &FeatureList, param: &str, theta: f64, h: f64) -> (Evaluated, Vec<V3>) {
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
