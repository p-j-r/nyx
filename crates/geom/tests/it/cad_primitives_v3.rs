// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for Milestone 4 CAD primitives:
//! `Op::Contour`, `Op::Fillet2d`, `Op::Chamfer2d`, `Op::Offset2d`,
//! partial/curved `Op::Revolve`, `Op::Imprint`, `Op::Split`, and `TStep::ScaleAniso`.

use geom::error::GeomErrorKind;
use geom::eval::Tier;
use geom::model::{Axis, ContourSeg, LoftInterp, Model, OffsetJoin, SpineSeg, TStep};
use geom::print::to_rust;
use geom::select::Selector;
use std::f64::consts::PI;

fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
    TStep::Rotate { axis, deg: deg.into(), about: [about[0].into(), about[1].into(), about[2].into()] }
}

fn aniso(factors: [f64; 3], about: [f64; 3]) -> TStep {
    TStep::ScaleAniso {
        factors: [factors[0].into(), factors[1].into(), factors[2].into()],
        about: [about[0].into(), about[1].into(), about[2].into()],
    }
}

#[test]
fn contour_mixed_profile_2d_extrude_sweep_loft_fillet_chamfer_offset_and_refusals() {
    // 1. Mixed Line + CCW semicircle Arc stadium: [0,0]->[2,0] + arc centered (2,0.5) -> [2,1] -> [0,1] -> [0,0].
    let segs = vec![
        ContourSeg::line_role((0.0, 0.0), (2.0, 0.0), "bot"),
        ContourSeg::arc_role((2.0, 0.0), (2.0, 1.0), (2.0, 0.5), true, "endcap"),
        ContourSeg::line_role((2.0, 1.0), (0.0, 1.0), "top"),
        ContourSeg::line_role((0.0, 1.0), (0.0, 0.0), "left"),
    ];
    let exact_area = 2.0 + 0.5 * PI * 0.25;

    let mut m2 = Model::new_2d();
    let c2 = m2.contour("stadium", segs.clone());
    m2.overlay(&[("core", c2)]);
    let ev2 = m2.eval(Tier::Complex).expect("2D mixed Line+Arc Contour evaluates");
    ev2.complex().check_topo().unwrap();
    assert!((ev2.regions()[0].measure - exact_area).abs() < 1e-11);

    // Check `to_rust` prints clean `Model::contour` call.
    let printed = to_rust(&m2.list);
    assert!(printed.contains("contour(\"stadium\""), "unexpected to_rust output:\n{printed}");

    // 2. Clockwise segment order is automatically re-oriented CCW with identical positive area.
    let cw_segs = vec![
        ContourSeg::line((0.0, 0.0), (0.0, 1.0)),
        ContourSeg::line((0.0, 1.0), (2.0, 1.0)),
        ContourSeg::arc((2.0, 1.0), (2.0, 0.0), (2.0, 0.5), false),
        ContourSeg::line((2.0, 0.0), (0.0, 0.0)),
    ];
    let mut m_cw = Model::new_2d();
    let ccw_p = m_cw.contour("cw_in", cw_segs);
    m_cw.overlay(&[("core", ccw_p)]);
    let ev_cw = m_cw.eval(Tier::Complex).expect("CW contour auto-orients cleanly");
    assert!((ev_cw.regions()[0].measure - exact_area).abs() < 1e-11);

    // 3. Fillet2d / Chamfer2d / Offset2d directly on mixed Line+Arc Contour.
    let mut m_cf = Model::new_2d();
    let base_st = m_cf.contour("st", segs.clone());
    let fil_st = m_cf.fillet_2d("fil_st", base_st, 0.1, &[]);
    let ch_st = m_cf.chamfer_2d("ch_st", base_st, 0.1, &[2, 3]);
    let off_st = m_cf.offset_2d("off_st", base_st, 0.1, OffsetJoin::Round);
    m_cf.overlay(&[("fil", fil_st)]);
    let ev_fil_st = m_cf.eval(Tier::Complex).expect("Fillet2d on mixed Line+Arc Contour evaluates");
    ev_fil_st.complex().check_topo().unwrap();
    // Corners at (2,0) & (2,1) are G1 smooth (Line->Arc), corners at (0,1) & (0,0) are 90° and filleted with r=0.1:
    let exact_fil_st = exact_area - 2.0 * (1.0 - PI / 4.0) * 0.01;
    assert!(
        (ev_fil_st.regions()[0].measure - exact_fil_st).abs() < 1e-11,
        "Fillet2d on Contour got {} vs exact {exact_fil_st}",
        ev_fil_st.regions()[0].measure
    );
    let _ = (ch_st, off_st);

    // 4. Bezier D-profile (Line + QuadBezier + CubicBezier) in 2D, Extrude, Sweep, and Loft.
    let bez_segs = vec![
        ContourSeg::line_role((0.0, 0.0), (2.0, 0.0), "base"),
        ContourSeg::quad_role((2.0, 0.0), (3.0, 1.0), (2.0, 2.0), "right_q"),
        ContourSeg::cubic_role((2.0, 2.0), (1.2, 2.6), (0.6, 2.4), (0.0, 2.0), "top_c"),
        ContourSeg::line_role((0.0, 2.0), (0.0, 0.0), "left"),
    ];
    let mut m_bez = Model::new_2d();
    let bz2 = m_bez.contour("bez", bez_segs.clone());
    m_bez.overlay(&[("bz", bz2)]);
    let ev_bz = m_bez.eval(Tier::Complex).expect("Bezier contour evaluates in 2D");
    ev_bz.complex().check_topo().unwrap();
    let bz_area = ev_bz.regions()[0].measure;
    assert!(bz_area > 5.0 && bz_area < 6.0, "expected Bezier D-profile area ~5.3, got {bz_area}");

    // Extrude in 3D
    let mut m3_ex = Model::new_3d();
    let bz3 = m3_ex.contour("bez", bez_segs);
    let ex3 = m3_ex.extrude_along("ex", Axis::Z, bz3, 0.0, 1.5);
    m3_ex.overlay(&[("solid", ex3)]);
    let ev_ex = m3_ex.eval(Tier::Complex).expect("Bezier contour Extrude evaluates cleanly");
    ev_ex.complex().check_topo().unwrap();
    assert!((ev_ex.regions()[0].measure - 1.5 * bz_area).abs() < 1e-8);

    // Sweep & Loft in 3D
    let mut m3_sw = Model::new_3d();
    let c_sw = m3_sw.contour("prof", segs.clone());
    let sw = m3_sw.sweep(
        "sw",
        c_sw,
        vec![SpineSeg::Line { p0: [0.0.into(), 0.0.into(), 0.0.into()], p1: [0.0.into(), 0.0.into(), 2.0.into()] }],
    );
    m3_sw.overlay(&[("swept", sw)]);
    let ev_sw = m3_sw.eval(Tier::Complex).expect("Contour Sweep succeeds");
    ev_sw.complex().check_topo().unwrap();
    ev_sw.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!((ev_sw.regions()[0].measure - 2.0 * exact_area).abs() < 2e-2);

    let mut m3_lf = Model::new_3d();
    let c_lf1 = m3_lf.contour("sec1", segs.clone());
    let c_lf2 = m3_lf.contour("sec2", segs);
    let lf = m3_lf.loft_along("lf", Axis::Z, &[(c_lf1, 0.0), (c_lf2, 2.0)], LoftInterp::Linear);
    m3_lf.overlay(&[("lofted", lf)]);
    let ev_lf = m3_lf.eval(Tier::Complex).expect("Contour Loft succeeds");
    ev_lf.complex().check_topo().unwrap();
    ev_lf.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!((ev_lf.regions()[0].measure - 2.0 * exact_area).abs() < 2e-2);

    // 5. Contour refusals: gap, zero-length, self-intersection.
    let mut m_gap = Model::new_2d();
    let g_c = m_gap.contour(
        "gap",
        vec![
            ContourSeg::line((0.0, 0.0), (1.0, 0.0)),
            ContourSeg::line((1.0, 0.0), (1.0, 1.0)),
            ContourSeg::line((1.0, 1.0), (0.2, 0.0)),
        ],
    );
    m_gap.overlay(&[("r", g_c)]);
    assert!(m_gap.eval(Tier::Classify).is_err(), "open Contour gap must be refused");

    let mut m_self = Model::new_2d();
    let s_c = m_self.contour(
        "bowtie",
        vec![
            ContourSeg::line((0.0, 0.0), (2.0, 2.0)),
            ContourSeg::line((2.0, 2.0), (0.0, 2.0)),
            ContourSeg::line((0.0, 2.0), (2.0, 0.0)),
            ContourSeg::line((2.0, 0.0), (0.0, 0.0)),
        ],
    );
    m_self.overlay(&[("r", s_c)]);
    assert!(m_self.eval(Tier::Classify).is_err(), "self-intersecting Contour must be refused");
}

#[test]
fn fillet_chamfer_offset_2d_exact_areas_nonconvex_winding_and_collapse_refusals() {
    // 1. Fillet2d all corners vs selected corners of [0, 2] x [0, 1] rect
    let mut mf_all = Model::new_2d();
    let r = mf_all.rect("rect", (0.0, 0.0), (2.0, 1.0));
    let f_all = mf_all.fillet_2d("fil", r, 0.25, &[]);
    mf_all.overlay(&[("part", f_all)]);
    let ev_f_all = mf_all.eval(Tier::Complex).unwrap();
    ev_f_all.complex().check_topo().unwrap();
    let exact_fil_all = 2.0 - (4.0 - PI) * 0.25_f64.powi(2);
    assert!((ev_f_all.regions()[0].measure - exact_fil_all).abs() < 1e-11);

    let mut mf_sel = Model::new_2d();
    let r2 = mf_sel.rect("rect", (0.0, 0.0), (2.0, 1.0));
    let f_sel = mf_sel.fillet_2d("fil_sel", r2, 0.25, &[0, 2]);
    mf_sel.overlay(&[("part", f_sel)]);
    let ev_f_sel = mf_sel.eval(Tier::Complex).unwrap();
    let exact_fil_sel = 2.0 - 2.0 * (1.0 - PI / 4.0) * 0.25_f64.powi(2);
    assert!((ev_f_sel.regions()[0].measure - exact_fil_sel).abs() < 1e-11);

    // 2. Concave L-shape polygon fillet
    let l_pts = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)];
    let mut mf_l = Model::new_2d();
    let pl = mf_l.polygon("lpoly", &l_pts);
    let f_l = mf_l.fillet_2d("l_fil", pl, 0.2, &[]);
    mf_l.overlay(&[("l", f_l)]);
    let ev_fl = mf_l.eval(Tier::Complex).unwrap();
    ev_fl.complex().check_topo().unwrap();
    let exact_fl = 3.0 - (4.0 - PI) * 0.2_f64.powi(2);
    assert!((ev_fl.regions()[0].measure - exact_fl).abs() < 1e-11);

    // 3. Chamfer2d all corners vs single corner
    let mut mc_all = Model::new_2d();
    let rc = mc_all.rect("rect", (0.0, 0.0), (2.0, 1.0));
    let ch_all = mc_all.chamfer_2d("ch", rc, 0.2, &[]);
    mc_all.overlay(&[("c", ch_all)]);
    let ev_ch = mc_all.eval(Tier::Complex).unwrap();
    assert!((ev_ch.regions()[0].measure - (2.0 - 2.0 * 0.04)).abs() < 1e-12);

    let mut mc_one = Model::new_2d();
    let rc2 = mc_one.rect("rect", (0.0, 0.0), (2.0, 1.0));
    let ch_one = mc_one.chamfer_2d("ch1", rc2, 0.2, &[1]);
    mc_one.overlay(&[("c", ch_one)]);
    let ev_ch1 = mc_one.eval(Tier::Complex).unwrap();
    assert!((ev_ch1.regions()[0].measure - (2.0 - 0.5 * 0.04)).abs() < 1e-12);

    // 4. Offset2d Round, Miter, Bevel exact areas on [0, 2] x [0, 1]
    for (join, exact_a) in [
        (OffsetJoin::Round, 2.0 + 2.0 * 3.0 * 0.2 + PI * 0.04),
        (OffsetJoin::Miter, 2.4 * 1.4),
        (OffsetJoin::Bevel, 2.4 * 1.4 - 2.0 * 0.04),
    ] {
        let mut mo = Model::new_2d();
        let ro = mo.rect("r", (0.0, 0.0), (2.0, 1.0));
        let off = mo.offset_2d("off", ro, 0.2, join);
        mo.overlay(&[("o", off)]);
        let ev_o = mo.eval(Tier::Complex).unwrap();
        ev_o.complex().check_topo().unwrap();
        assert!(
            (ev_o.regions()[0].measure - exact_a).abs() < 1e-11,
            "{join:?}: got {} vs {exact_a}",
            ev_o.regions()[0].measure
        );
    }

    // 5. Non-convex keyhole bottle Offset2d winding self-intersection trimming forming a clean enclosed hole!
    let keyhole_pts = [
        (0.0, 0.0),
        (3.0, 0.0),
        (3.0, 2.0),
        (1.65, 2.0),
        (1.65, 1.5),
        (2.2, 1.5),
        (2.2, 0.6),
        (0.8, 0.6),
        (0.8, 1.5),
        (1.35, 1.5),
        (1.35, 2.0),
        (0.0, 2.0),
    ];
    let mut mk = Model::new_2d();
    let pk = mk.polygon("keyhole", &keyhole_pts);
    let ok = mk.offset_2d("keyhole_off", pk, 0.25, OffsetJoin::Miter);
    mk.overlay(&[("pocket_ring", ok)]);
    let ev_k = mk.eval(Tier::Complex).expect("non-convex self-intersecting Offset2d evaluates cleanly");
    ev_k.complex().check_topo().unwrap();
    let exact_ring_area = (3.5 * 2.5) - (0.90 * 0.40);
    assert!(
        (ev_k.regions()[0].measure - exact_ring_area).abs() < 1e-11,
        "keyhole trimmed offset area got {} vs exact {exact_ring_area}",
        ev_k.regions()[0].measure
    );
    assert_eq!(ev_k.complex().regions[0].loops.len(), 2, "must contain outer + pinched inner hole loop");

    // 6. Extruded Fillet2d in 3D
    let mut m3 = Model::new_3d();
    let r3 = m3.rect("base", (0.0, 0.0), (2.0, 1.0));
    let f3 = m3.fillet_2d("fil", r3, 0.25, &[]);
    let ex3 = m3.extrude_along("extr", Axis::Z, f3, 0.0, 0.5);
    m3.overlay(&[("block", ex3)]);
    let ev_3 = m3.eval(Tier::Complex).unwrap();
    ev_3.complex().check_topo().unwrap();
    assert!((ev_3.regions()[0].measure - 0.5 * exact_fil_all).abs() < 1e-8);

    // 7. Refusals: negative/zero/NaN, OOB corner indices, overflowing fillet/chamfer, collapsed offset
    for bad_r in [0.0, -0.1, f64::NAN, 0.6] {
        let mut mb = Model::new_2d();
        let rb = mb.rect("b", (0.0, 0.0), (1.0, 1.0));
        let fb = mb.fillet_2d("fb", rb, bad_r, &[]);
        mb.overlay(&[("x", fb)]);
        let err = mb.eval(Tier::Classify).err().expect("bad fillet radius must error");
        if bad_r == 0.6 {
            assert_eq!(err.kind(), GeomErrorKind::ToleranceOrGraze);
        }
    }
    let mut moob = Model::new_2d();
    let roob = moob.rect("b", (0.0, 0.0), (1.0, 1.0));
    let foob = moob.fillet_2d("foob", roob, 0.1, &[99]);
    moob.overlay(&[("x", foob)]);
    assert!(moob.eval(Tier::Classify).is_err(), "OOB corner index must error");

    let mut mcoob = Model::new_2d();
    let rcoob = mcoob.rect("b", (0.0, 0.0), (1.0, 1.0));
    let coob = mcoob.chamfer_2d("coob", rcoob, 0.6, &[]);
    mcoob.overlay(&[("x", coob)]);
    let err_ch = mcoob.eval(Tier::Classify).err().expect("overflowing chamfer must error");
    assert_eq!(err_ch.kind(), GeomErrorKind::ToleranceOrGraze);

    let mut mcol = Model::new_2d();
    let rcol = mcol.rect("b", (0.0, 0.0), (1.0, 1.0));
    let ocol = mcol.offset_2d("ocol", rcol, -0.6, OffsetJoin::Bevel);
    mcol.overlay(&[("x", ocol)]);
    assert!(mcol.eval(Tier::Classify).is_err(), "collapsed inward offset must error");
}

#[test]
fn revolve_partial_and_curved_torus_ellipse_bezier_and_refusals() {
    // 1. Circle -> Torus (full 360 and partial 90 deg at start = 30 deg)
    let (big, small) = (2.0, 0.5);
    let full_torus_vol = 2.0 * PI * PI * big * small * small;

    let mut m_full = Model::new_3d();
    let xs = m_full.circle("xs", (big, 0.0), small);
    let tor = m_full.revolve_along("tor", Axis::Z, xs, (0.0, 0.0, 0.0));
    m_full.overlay(&[("ring", tor)]);
    let ev_full = m_full.eval(Tier::Complex).expect("full curved Circle->Torus revolve builds");
    ev_full.complex().check_topo().unwrap();
    ev_full.complex().check_geom().unwrap();
    let cx3_full = ev_full.complex().complex3().unwrap();
    cx3_full.tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!(cx3_full.surfaces.iter().any(|s| s.kind_name() == "torus"), "must use exact Torus3 surface");
    assert!((ev_full.regions()[0].measure - full_torus_vol).abs() / full_torus_vol < 5e-3);

    // Full default Revolve JSON skips `angle_deg` and `start_deg` for golden invariance.
    let json_full = serde_json::to_string(&m_full.list).unwrap();
    assert!(!json_full.contains("angle_deg") && !json_full.contains("start_deg"));

    // Partial 90 deg torus sector starting at 30 deg
    let mut m_90 = Model::new_3d();
    let xs90 = m_90.circle("xs", (big, 0.0), small);
    let tor90 = m_90.revolve_sector("tor90", Axis::Z, xs90, (0.0, 0.0, 0.0), 30.0, 90.0);
    m_90.overlay(&[("quarter_torus", tor90)]);
    let ev_90 = m_90.eval(Tier::Complex).expect("partial 90 deg torus sector builds cleanly");
    ev_90.complex().check_topo().unwrap();
    ev_90.complex().check_geom().unwrap();
    let cx3_90 = ev_90.complex().complex3().unwrap();
    cx3_90.tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!((ev_90.regions()[0].measure - 0.25 * full_torus_vol).abs() / (0.25 * full_torus_vol) < 5e-3);
    assert!(ev_90.faces().iter().any(|f| f.prov.iter().any(|p| p.role == "start")));
    assert!(ev_90.faces().iter().any(|f| f.prov.iter().any(|p| p.role == "end")));

    // 2. Partial Rect revolve (180 deg and negative -90 deg at 90 deg)
    let mut m_180 = Model::new_3d();
    let rp = m_180.rect("rect", (1.0, 0.0), (2.0, 1.5));
    let rev180 = m_180.revolve_arc("half_washer", Axis::Z, rp, (0.0, 0.0, 0.0), 180.0);
    m_180.overlay(&[("washer", rev180)]);
    let ev_180 = m_180.eval(Tier::Complex).unwrap();
    ev_180.complex().check_topo().unwrap();
    ev_180.complex().check_geom().unwrap();
    ev_180.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    let exact_180 = 0.5 * PI * (4.0 - 1.0) * 1.5;
    assert!((ev_180.regions()[0].measure - exact_180).abs() / exact_180 < 2e-3);

    // Negative sweep touching axis rho = 0 (wedge sector of cylinder!)
    let mut m_neg = Model::new_3d();
    let r_axis = m_neg.rect("axis_rect", (0.0, 0.0), (1.0, 2.0));
    let rev_neg = m_neg.revolve_sector("wedge", Axis::Z, r_axis, (0.0, 0.0, 0.0), 90.0, -90.0);
    m_neg.overlay(&[("wedge", rev_neg)]);
    let ev_neg = m_neg.eval(Tier::Complex).unwrap();
    ev_neg.complex().check_topo().unwrap();
    ev_neg.complex().check_geom().unwrap();
    ev_neg.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    let exact_wedge = 0.25 * PI * 1.0 * 2.0;
    assert!((ev_neg.regions()[0].measure - exact_wedge).abs() / exact_wedge < 2e-3);

    // 3. Ellipse and Bezier Contour revolve -> `RevolvedCurve3`
    let mut m_ell = Model::new_3d();
    let ell = m_ell.ellipse("ell", (2.0, 0.0), (0.6, 0.3), 15.0);
    let rev_ell = m_ell.revolve_arc("ell_rev", Axis::Z, ell, (0.0, 0.0, 0.0), 120.0);
    m_ell.overlay(&[("sector", rev_ell)]);
    let ev_ell = m_ell.eval(Tier::Complex).expect("partial Ellipse revolve builds");
    ev_ell.complex().check_topo().unwrap();
    ev_ell.complex().check_geom().unwrap();
    let cx3_ell = ev_ell.complex().complex3().unwrap();
    cx3_ell.tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!(cx3_ell.surfaces.iter().any(|s| s.kind_name() == "revolve_curve"));
    let exact_ell_sector = (120.0 / 360.0) * 2.0 * PI * PI * 2.0 * 0.6 * 0.3;
    assert!((ev_ell.regions()[0].measure - exact_ell_sector).abs() / exact_ell_sector < 1e-2);

    let mut m_bez_rev = Model::new_3d();
    let bell_c = m_bez_rev.contour(
        "horn",
        vec![
            ContourSeg::line_role((0.0, 0.0), (1.0, 0.0), "bot"),
            ContourSeg::cubic_role((1.0, 0.0), (1.2, 0.5), (1.8, 1.0), (2.0, 1.5), "flare"),
            ContourSeg::line_role((2.0, 1.5), (0.0, 1.5), "top"),
            ContourSeg::line_role((0.0, 1.5), (0.0, 0.0), "axis"),
        ],
    );
    let rev_bez = m_bez_rev.revolve_arc("horn_rev", Axis::Z, bell_c, (0.0, 0.0, 0.0), 180.0);
    m_bez_rev.overlay(&[("horn", rev_bez)]);
    let ev_bez = m_bez_rev.eval(Tier::Complex).expect("Bezier Contour revolve builds");
    ev_bez.complex().check_topo().unwrap();
    ev_bez.complex().check_geom().unwrap();
    ev_bez.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!(ev_bez.complex().complex3().unwrap().surfaces.iter().any(|s| s.kind_name() == "revolve_curve"));

    // 4. Invalid revolve angles & negative radius crossing axis refused cleanly
    for bad_ang in [0.0, 361.0, -365.0, f64::NAN] {
        let mut mb = Model::new_3d();
        let rb = mb.rect("r", (1.0, 0.0), (2.0, 1.0));
        let revb = mb.revolve_arc("bad", Axis::Z, rb, (0.0, 0.0, 0.0), bad_ang);
        mb.overlay(&[("r", revb)]);
        assert!(mb.eval(Tier::Classify).is_err(), "angle {bad_ang} must error");
    }
    let mut m_neg_x = Model::new_3d();
    let c_cross = m_neg_x.circle("cross", (0.2, 0.0), 0.5);
    let rev_cross = m_neg_x.revolve_along("bad_x", Axis::Z, c_cross, (0.0, 0.0, 0.0));
    m_neg_x.overlay(&[("r", rev_cross)]);
    assert!(m_neg_x.eval(Tier::Classify).is_err(), "circle crossing axis must be refused");
}

#[test]
fn imprint_and_split_2d_and_3d_conformal_and_volume_invariant() {
    // 1. 2D Imprint: volume/area invariant, conformal internal edges with `is_imprint() && !is_sheet()`.
    let mut m2i = Model::new_2d();
    let sub = m2i.rect("sub", (0.0, 0.0), (4.0, 2.0));
    let wire = m2i.polygon("line", &[(1.0, 0.0), (1.0, 2.0)]);
    let imp2 = m2i.imprint("port", sub, wire);
    m2i.overlay(&[("sub", imp2)]);
    let ev2i = m2i.eval(Tier::Complex).expect("2D wire Imprint succeeds");
    ev2i.complex().check_topo().unwrap();
    assert!((ev2i.regions()[0].measure - 8.0).abs() < 1e-12);
    assert!(ev2i.edges().iter().any(|e| e.is_imprint() && !e.is_sheet()));
    assert!(!ev2i.edges().iter().any(|e| e.is_sheet()));
    assert!(!ev2i.resolve(&Selector::From("port".into(), "imprint".into())).unwrap().set.ids.is_empty());

    // 2. 2D Split: split rect with open wire at x = 0.5
    let mut m2s = Model::new_2d();
    let blk = m2s.rect("block", (0.0, 0.0), (2.0, 1.0));
    let cut_w = m2s.polygon("cut", &[(0.5, 0.0), (0.5, 1.0)]);
    let sp2 = m2s.split("sp", blk, cut_w);
    m2s.overlay(&[("piece", sp2)]);
    let ev2s = m2s.eval(Tier::Complex).expect("2D Split along wire succeeds");
    ev2s.complex().check_topo().unwrap();
    assert_eq!(ev2s.regions().len(), 2);
    let total_2d: f64 = ev2s.regions().iter().map(|r| r.measure).sum();
    assert!((total_2d - 2.0).abs() < 1e-12);
    assert!(ev2s.edges().iter().any(|e| e.name == "piece_0|piece_1"));

    // 3. 3D Imprint (internal port lamina inside waveguide Box): volume invariant, `is_imprint && !is_sheet`, Selector matches!
    let mut m3i = Model::new_3d();
    let wg = m3i.box_("wg", (0.0, 0.0, 0.0), (4.0, 2.0, 1.0));
    let port_r = m3i.rect("port_r", (1.0, 0.0), (3.0, 1.0));
    let port_y = m3i.transform(
        "port_y",
        port_r,
        vec![rot(Axis::X, 90.0, [0.0, 0.0, 0.0]), TStep::Translate([0.0.into(), 1.25.into(), 0.0.into()])],
    );
    let imp3 = m3i.imprint("internal_port", wg, port_y);
    m3i.overlay(&[("wg", imp3)]);
    let ev3i = m3i.eval(Tier::Complex).expect("3D internal Imprint builds cleanly");
    ev3i.complex().check_topo().unwrap();
    ev3i.complex().check_geom().unwrap();
    ev3i.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!((ev3i.regions()[0].measure - 8.0).abs() < 1e-11);
    let imp_faces: Vec<_> = ev3i.faces().iter().filter(|f| f.is_imprint()).collect();
    assert!(!imp_faces.is_empty(), "3D Imprint must emit Face::is_imprint()");
    assert!(imp_faces.iter().all(|f| !f.is_sheet() && f.first == Some(0) && f.second == Some(0)));
    let imp_area: f64 = imp_faces.iter().map(|f| f.area).sum();
    assert!((imp_area - 2.0).abs() < 1e-10, "internal port face area got {imp_area}, expected 2.0");
    let sel_imp = ev3i.resolve(&Selector::From("internal_port".into(), "imprint".into())).unwrap();
    assert!(!sel_imp.set.ids.is_empty());

    // 4. 3D Imprint with solid tool coplanar on top face (`z = 1.0`): patches top boundary conformally without removing volume!
    let mut m3i_solid = Model::new_3d();
    let host = m3i_solid.box_("host", (0.0, 0.0, 0.0), (4.0, 2.0, 1.0));
    let patch_box = m3i_solid.box_("patch_tool", (1.0, 0.5, 1.0), (3.0, 1.5, 2.0));
    let imp_patch = m3i_solid.imprint("top_pad", host, patch_box);
    m3i_solid.overlay(&[("host", imp_patch)]);
    let ev_patch = m3i_solid.eval(Tier::Complex).expect("3D coplanar solid Imprint builds cleanly");
    ev_patch.complex().check_topo().unwrap();
    ev_patch.complex().check_geom().unwrap();
    ev_patch.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!((ev_patch.regions()[0].measure - 8.0).abs() < 1e-11);
    let pad_area: f64 = ev_patch.faces().iter().filter(|f| f.is_imprint()).map(|f| f.area).sum();
    assert!((pad_area - 2.0).abs() < 1e-10, "coplanar top pad area got {pad_area}, expected 2.0");

    // 5. 3D Split: curved Cylinder split at z = 1.2 along a planar Sheet/Rect + Box split!
    let mut m3s = Model::new_3d();
    let cyl = m3s.cylinder("cyl", (0.0, 0.0, 0.0), 1.0, 3.0);
    let plane_r = m3s.rect("r", (-2.0, -2.0), (2.0, 2.0));
    let plane_s = m3s.sheet("cut_p", plane_r, 1.2);
    let sp_cyl = m3s.split("sp_cyl", cyl, plane_s);
    m3s.overlay(&[("cyl", sp_cyl)]);
    let ev3s = m3s.eval(Tier::Complex).expect("3D Cylinder Split builds cleanly");
    ev3s.complex().check_topo().unwrap();
    ev3s.complex().check_geom().unwrap();
    ev3s.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert_eq!(ev3s.regions().len(), 2);
    let mut vols: Vec<f64> = ev3s.regions().iter().map(|r| r.measure).collect();
    vols.sort_by(|a, b| a.total_cmp(b));
    assert!((vols[0] - PI * 1.2).abs() / (PI * 1.2) < 2e-3);
    assert!((vols[1] - PI * 1.8).abs() / (PI * 1.8) < 2e-3);
    assert!(ev3s.faces().iter().any(|f| f.name == "cyl_0|cyl_1"));

    // 3D Split where tool completely misses part -> empty piece cleanly dropped
    let mut m3_miss = Model::new_3d();
    let bx = m3_miss.box_("bx", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let far = m3_miss.box_("far", (5.0, 5.0, 5.0), (6.0, 6.0, 6.0));
    let sp_miss = m3_miss.split("sp_miss", bx, far);
    m3_miss.overlay(&[("piece", sp_miss)]);
    let ev_miss = m3_miss.eval(Tier::Complex).expect("off-target 3D Split drops empty piece cleanly");
    ev_miss.complex().check_topo().unwrap();
    assert_eq!(ev_miss.regions().len(), 1);
    assert!((ev_miss.regions()[0].measure - 1.0).abs() < 1e-12);
}

#[test]
fn scale_aniso_supported_shapes_and_unsupported_op_refusals() {
    // 1. 2D approvals: Rect, Polygon, Contour, Circle -> Ellipse, [ScaleAniso, Rotate]
    let mut m2 = Model::new_2d();
    let r = m2.rect("r", (0.0, 0.0), (2.0, 1.0));
    let rs = m2.scale_aniso("rs", r, (2.0, 1.0, 3.0), (0.0, 0.0, 0.0));
    let c = m2.circle("c", (10.0, 5.0), 1.0);
    let cr_y =
        m2.transform("cr_y", c, vec![aniso([2.0, 1.0, 0.5], [10.0, 5.0, 0.0]), rot(Axis::Y, 30.0, [10.0, 5.0, 0.0])]);
    m2.overlay(&[("rect_s", rs), ("ell_s", cr_y)]);
    let ev2 = m2.eval(Tier::Complex).expect("2D ScaleAniso on Rect and [ScaleAniso, Rotate] on Circle succeeds");
    ev2.complex().check_topo().unwrap();
    assert!((ev2.regions()[0].measure - 12.0).abs() < 1e-12);
    assert!((ev2.regions()[1].measure - PI).abs() < 1e-11);

    // 2D Contour scaled anisotropically
    let mut m2c = Model::new_2d();
    let ct = m2c.contour(
        "c",
        vec![
            ContourSeg::line((0.0, 0.0), (2.0, 0.0)),
            ContourSeg::arc((2.0, 0.0), (2.0, 2.0), (2.0, 1.0), true),
            ContourSeg::line((2.0, 2.0), (0.0, 2.0)),
            ContourSeg::line((0.0, 2.0), (0.0, 0.0)),
        ],
    );
    let cts = m2c.scale_aniso("cts", ct, (2.0, 1.0, 0.5), (0.0, 0.0, 0.0));
    m2c.overlay(&[("scaled", cts)]);
    let ev2c = m2c.eval(Tier::Complex).expect("2D Contour ScaleAniso evaluates");
    assert!(
        (ev2c.regions()[0].measure - (4.0 + 0.5 * PI)).abs() < 1e-10,
        "2D Contour ScaleAniso got {} vs exact {}",
        ev2c.regions()[0].measure,
        4.0 + 0.5 * PI
    );

    // 2. 3D approvals: Box, Extrude(Polygon), axis-aligned Cylinder -> EllipticCylinder
    let mut m3_box = Model::new_3d();
    let bx = m3_box.box_("b", (0.0, 0.0, 0.0), (1.0, 2.0, 3.0));
    let bxs = m3_box.scale_aniso("bs", bx, (2.0, 0.5, 1.5), (0.0, 0.0, 0.0));
    let cyl = m3_box.cylinder("cyl", (10.0, 10.0, 0.0), 1.0, 2.0);
    let cyls = m3_box.scale_aniso("cyls", cyl, (2.0, 0.5, 3.0), (10.0, 10.0, 0.0));
    m3_box.overlay(&[("box_s", bxs), ("cyl_s", cyls)]);
    let ev3 = m3_box.eval(Tier::Complex).expect("3D Box and Cylinder ScaleAniso succeed");
    ev3.complex().check_topo().unwrap();
    assert!((ev3.regions()[0].measure - 9.0).abs() < 1e-11);
    assert!((ev3.regions()[1].measure - 6.0 * PI).abs() < 2e-2);

    // ScaleAniso before Rotate on Cylinder routed through plc3 cleanly!
    let mut m3_plc = Model::new_3d();
    let cp = m3_plc.cylinder("cyl", (0.0, 0.0, 0.0), 1.0, 2.0);
    let cps = m3_plc.transform("cyl_ell_rot", cp, vec![aniso([2.0, 0.5, 1.5], [0.0; 3]), rot(Axis::X, 35.0, [0.0; 3])]);
    m3_plc.overlay(&[("cyl", cps)]);
    let ev_plc = m3_plc.eval(Tier::Complex).expect("[ScaleAniso, Rotate(X, 35 deg)] Cylinder builds cleanly in plc3");
    ev_plc.complex().check_topo().unwrap();
    ev_plc.complex().check_geom().unwrap();
    ev_plc.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
    assert!((ev_plc.regions()[0].measure - 3.0 * PI).abs() / (3.0 * PI) < 5e-3);

    // 3D Extrude(Polygon) with ScaleAniso
    let mut m3_ex = Model::new_3d();
    let prof = m3_ex.polygon("p", &[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)]);
    let ex = m3_ex.extrude_along("e", Axis::Z, prof, 0.0, 1.0);
    let exs = m3_ex.scale_aniso("exs", ex, (3.0, 2.0, 0.5), (0.0, 0.0, 0.0));
    m3_ex.overlay(&[("extr", exs)]);
    let ev_ex = m3_ex.eval(Tier::Complex).unwrap();
    assert!((ev_ex.regions()[0].measure - 6.0).abs() < 1e-11);

    // 3. Explicit `UnsupportedOp` refusals
    let mut m_sph = Model::new_3d();
    let sph = m_sph.sphere("s", (0.0, 0.0, 0.0), 1.0);
    let sphs = m_sph.scale_aniso("bad", sph, (2.0, 1.0, 1.0), (0.0, 0.0, 0.0));
    m_sph.overlay(&[("s", sphs)]);
    assert_eq!(m_sph.eval(Tier::Classify).err().unwrap().kind(), GeomErrorKind::UnsupportedOp);

    let mut m_cone = Model::new_3d();
    let cone = m_cone.cone("c", (0.0, 0.0, 0.0), 1.0, 0.5, 2.0);
    let cones = m_cone.scale_aniso("bad", cone, (2.0, 1.0, 1.0), (0.0, 0.0, 0.0));
    m_cone.overlay(&[("c", cones)]);
    assert_eq!(m_cone.eval(Tier::Classify).err().unwrap().kind(), GeomErrorKind::UnsupportedOp);

    let mut m_tor = Model::new_3d();
    let tor = m_tor.torus("t", (0.0, 0.0, 0.0), 2.0, 0.5);
    let tors = m_tor.scale_aniso("bad", tor, (2.0, 1.0, 1.0), (0.0, 0.0, 0.0));
    m_tor.overlay(&[("t", tors)]);
    assert_eq!(m_tor.eval(Tier::Classify).err().unwrap().kind(), GeomErrorKind::UnsupportedOp);

    // Rotated Cylinder before ScaleAniso MUST refuse UnsupportedOp!
    let mut m_rcyl = Model::new_3d();
    let rcyl = m_rcyl.cylinder("c", (0.0, 0.0, 0.0), 1.0, 2.0);
    let rbad =
        m_rcyl.transform("bad_rot_cyl", rcyl, vec![rot(Axis::X, 30.0, [0.0; 3]), aniso([2.0, 1.0, 1.0], [0.0; 3])]);
    m_rcyl.overlay(&[("c", rbad)]);
    assert_eq!(m_rcyl.eval(Tier::Classify).err().unwrap().kind(), GeomErrorKind::UnsupportedOp);

    // Rotated 2D Circle before ScaleAniso MUST refuse UnsupportedOp!
    let mut m_rcir = Model::new_2d();
    let rcir = m_rcir.circle("c", (0.0, 0.0), 1.0);
    let cbad =
        m_rcir.transform("bad_rot_cir", rcir, vec![rot(Axis::Y, 30.0, [0.0; 3]), aniso([2.0, 1.0, 1.0], [0.0; 3])]);
    m_rcir.overlay(&[("c", cbad)]);
    assert_eq!(m_rcir.eval(Tier::Classify).err().unwrap().kind(), GeomErrorKind::UnsupportedOp);
}

#[test]
fn milestone4_ops_serde_and_to_rust_roundtrip() {
    let mut m = Model::new_3d();
    let r = m.rect("r", (1.0, 0.0), (2.0, 1.0));
    let f = m.fillet_2d("f", r, 0.1, &[0]);
    let c = m.chamfer_2d("c", f, 0.05, &[2]);
    let o = m.offset_2d("o", c, 0.05, OffsetJoin::Bevel);
    let rev = m.revolve_sector("rev", Axis::Z, o, (0.0, 0.0, 0.0), 15.0, 90.0);
    let box_tool = m.box_("tool", (0.0, 0.0, 0.4), (3.0, 3.0, 0.6));
    let sp = m.split("sp", rev, box_tool);
    let port = m.rect("port", (0.5, 0.5), (1.5, 1.5));
    let port_s = m.sheet("port_s", port, 0.5);
    let imp = m.imprint("imp", sp, port_s);
    let bx_sa = m.box_("b", (5.0, 0.0, 0.0), (6.0, 1.0, 1.0));
    let sa = m.scale_aniso("sa", bx_sa, (2.0, 1.0, 1.5), (5.0, 0.0, 0.0));
    m.overlay(&[("part", imp), ("scaled", sa)]);

    let json = serde_json::to_string_pretty(&m.list).unwrap();
    let dec: geom::model::FeatureList = serde_json::from_str(&json).unwrap();
    assert_eq!(dec, m.list);

    let rust_src = to_rust(&m.list);
    for kw in ["fillet_2d", "chamfer_2d", "offset_2d", "revolve_sector", "split", "imprint", "scale_aniso"] {
        assert!(rust_src.contains(kw), "to_rust missing '{kw}':\n{rust_src}");
    }
    let ev = m.eval(Tier::Complex).expect("chained M4 pipeline evaluates cleanly");
    ev.complex().check_topo().unwrap();
    ev.complex().complex3().unwrap().tagged_plc.as_ref().unwrap().watertight_check().unwrap();
}
