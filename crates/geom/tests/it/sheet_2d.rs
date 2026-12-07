// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for 2D zero-thickness `Op::Sheet` conductors (`FR-S1-1` / `O2-2` / `G1-1`).

use geom::eval::{Evaluator, Tier};
use geom::model::Model;
use geom::select::{EntityKind, Selector};

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-11 * a.abs().max(b.abs()).max(1.0)
}

#[test]
fn embedded_2d_open_segment_and_polyline_inside_single_domain() {
    let mut m = Model::new_2d();
    let box_ = m.rect("box", (0.0, -2.0), (10.0, 4.0));
    let seg = m.segment("seg", (2.0, 1.0), (5.0, 1.0));
    m.sheet("strip", seg, 0.0);
    // Test z offset in 2D Op::Sheet shifts local z by `z`
    let poly = m.polyline("poly", &[(6.0, 0.0), (7.5, 0.0), (8.5, 1.5)]);
    m.sheet("trace", poly, 0.5);
    m.overlay(&[("air", box_)]);

    let ev = m.eval(Tier::Complex).unwrap();
    let cx = ev.complex();
    cx.check().unwrap();
    assert_eq!(cx.dim, 2);
    assert!(cx.has_sheets());
    assert_eq!(cx.sheet_names(), vec!["strip".to_string(), "trace".to_string()]);
    assert!(close(cx.regions[0].measure, 60.0));

    let lm = ev.label_map().unwrap();
    let strip_labs = lm.boundary("strip");
    let trace_labs = lm.boundary("trace");
    assert!(!strip_labs.is_empty());
    assert!(!trace_labs.is_empty());
    assert_eq!(ev.select_labels(&Selector::Name("strip".into())).unwrap(), strip_labs);
    assert_eq!(ev.select_labels(&Selector::Name("trace".into())).unwrap(), trace_labs);

    let strip_sel = ev.resolve(&Selector::Name("strip".into())).unwrap();
    assert_eq!(strip_sel.set.kind, EntityKind::Edges);
    let strip_len: f64 = strip_sel
        .set
        .ids
        .iter()
        .map(|&ei| {
            let ed = &cx.edges[ei as usize];
            assert!(ed.is_sheet());
            assert_eq!(ed.left, Some(0));
            assert_eq!(ed.right, Some(0));
            ed.length
        })
        .sum();
    assert!(close(strip_len, 3.0), "strip_len={strip_len}");

    let trace_sel = ev.resolve(&Selector::From("trace".into(), "sheet".into())).unwrap();
    let trace_len: f64 = trace_sel
        .set
        .ids
        .iter()
        .map(|&ei| {
            let ed = &cx.edges[ei as usize];
            assert!(ed.is_sheet());
            assert_eq!(ed.left, Some(0));
            assert_eq!(ed.right, Some(0));
            assert!(ed.bbox.lo[2] >= 0.49 && ed.bbox.hi[2] <= 2.01);
            ed.length
        })
        .sum();
    assert!(close(trace_len, 1.5 + 1.0_f64.hypot(1.5)), "trace_len={trace_len}");

    let outer = ev.resolve(&Selector::Outer).unwrap();
    for &ei in &outer.set.ids {
        assert!(!cx.edges[ei as usize].is_sheet());
    }

    // Serde round-trip preserves 2D Op::Sheet and open polyline edges bit-identically.
    let json = serde_json::to_string(&m.list).unwrap();
    let decoded: geom::model::FeatureList = serde_json::from_str(&json).unwrap();
    let ev2 = Evaluator::new().eval(&decoded, Tier::Complex).unwrap();
    assert_eq!(ev2.complex().sheet_names(), cx.sheet_names());
    assert_eq!(ev2.complex().edges.len(), cx.edges.len());
}

#[test]
fn coincident_interface_closed_ring_and_zero_height_rect_2d_sheets() {
    let mut m = Model::new_2d();
    let si = m.rect("si", (0.0, -2.0), (10.0, 0.0));
    let air = m.rect("air", (0.0, 0.0), (10.0, 2.0));
    let strip = m.segment("strip_seg", (3.0, 0.0), (7.0, 0.0));
    m.sheet("if_strip", strip, 0.0);
    let ring_c = m.circle("ring_c", (5.0, 1.0), 0.4);
    m.sheet("ring", ring_c, 0.0);
    let wire_r = m.rect("wire_r", (1.0, 1.0), (2.0, 1.0));
    m.sheet("wire", wire_r, 0.0);
    m.overlay(&[("Si", si), ("Air", air)]);

    let ev = Evaluator::new().eval(&m.list, Tier::Complex).unwrap();
    let cx = ev.complex();
    cx.check().unwrap();
    assert_eq!(cx.sheet_names(), vec!["if_strip".to_string(), "ring".to_string(), "wire".to_string()]);
    let si_id = cx.regions.iter().position(|r| r.name == "Si").unwrap() as u32;
    let air_id = cx.regions.iter().position(|r| r.name == "Air").unwrap() as u32;
    assert!(close(cx.regions[si_id as usize].measure, 20.0));
    assert!(close(cx.regions[air_id as usize].measure, 20.0));

    let if_sel = ev.resolve(&Selector::Name("if_strip".into())).unwrap();
    assert_eq!(if_sel.set.ids.len(), 1);
    let ed = &cx.edges[if_sel.set.ids[0] as usize];
    assert!(ed.is_sheet());
    assert!(
        (ed.left == Some(air_id) && ed.right == Some(si_id)) || (ed.left == Some(si_id) && ed.right == Some(air_id))
    );
    assert!(close(ed.length, 4.0));

    // Remaining non-sheet interface still selected by interface(Air, Si) along [0..3] & [7..10]
    let full_if = ev.resolve(&Selector::Interface("Air".into(), Some("Si".into()))).unwrap();
    let full_len: f64 = full_if.set.ids.iter().map(|&i| cx.edges[i as usize].length).sum();
    assert!(close(full_len, 10.0), "full_len={full_len}");

    let ring_sel = ev.resolve(&Selector::Name("ring".into())).unwrap();
    let ring_len: f64 = ring_sel.set.ids.iter().map(|&i| cx.edges[i as usize].length).sum();
    assert!(close(ring_len, std::f64::consts::TAU * 0.4));

    let wire_sel = ev.resolve(&Selector::Name("wire".into())).unwrap();
    let wire_len: f64 = wire_sel.set.ids.iter().map(|&i| cx.edges[i as usize].length).sum();
    assert!(close(wire_len, 1.0));
}

#[test]
fn refuses_2d_finite_thickness_and_bare_open_segment_in_overlay() {
    let mut m_thick = Model::new_2d();
    let bx = m_thick.rect("bx", (0.0, 0.0), (2.0, 2.0));
    let seg = m_thick.segment("seg", (0.5, 1.0), (1.5, 1.0));
    m_thick.sheet_thick("bad", seg, 0.0, 1e-6, 0.0);
    m_thick.overlay(&[("air", bx)]);
    let Err(err_thick) = m_thick.eval(Tier::Complex) else {
        panic!("expected finite-thickness 2D sheet error");
    };
    assert!(err_thick.0.contains("thickness 0"), "unexpected error for thick 2D sheet: {}", err_thick.0);

    let mut m_bare = Model::new_2d();
    let seg2 = m_bare.segment("seg", (0.0, 0.0), (1.0, 0.0));
    m_bare.overlay(&[("bad", seg2)]);
    let Err(err_bare) = m_bare.eval(Tier::Complex) else {
        panic!("expected bare segment in overlay error");
    };
    assert!(err_bare.0.contains("at least 3 points"), "unexpected error for bare segment in overlay: {}", err_bare.0);
}

#[test]
fn trapezoid_trench_angles_and_pinchoff_validation() {
    use geom::model::RegionKind;
    for angle in [90.0_f64, 95.0, 109.0] {
        let mut m = Model::new_2d();
        let sub = m.rect("sub", (-20e-6, -10e-6), (20e-6, 0.0));
        let air = m.rect("air", (-20e-6, 0.0), (20e-6, 10e-6));
        let trench = m.trapezoid("trench", 0.0, -2e-6, 0.0, 4e-6, angle).unwrap();
        let sub_etched = m.difference("sub_e", sub, &[trench]);
        m.overlay(&[("air", air), ("sub", sub_etched)]);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        let dz = 2e-6;
        let expected_top = if (angle - 90.0).abs() < 1e-12 { 4e-6 } else { 4e-6 - 2.0 * dz / angle.to_radians().tan() };
        let expected_area = 40e-6 * 10e-6 - 0.5 * (4e-6 + expected_top) * dz;
        assert!(close(ev.regions()[1].measure, expected_area), "angle {angle} area mismatch");
    }

    // Steep inward angle that pinches top_width <= 0 is refused cleanly.
    let mut bad = Model::new_2d();
    assert!(bad.trapezoid("pinch", 0.0, 0.0, 5.0, 2.0, 60.0).is_err());
    let _ = RegionKind::Hole;
}

#[test]
fn hole_overlap_warning_triggers_only_when_material_overpaints_hole() {
    use geom::model::RegionKind;
    // Hole before Material without subtracting -> emits FR-B-10 warning
    let mut m_warn = Model::new_2d();
    let box_ = m_warn.rect("box", (0.0, 0.0), (10.0, 10.0));
    let hole = m_warn.rect("hole", (3.0, 3.0), (7.0, 7.0));
    m_warn.overlay_full(&[("via", hole, RegionKind::Hole, None), ("air", box_, RegionKind::Material, None)], &[]);
    let ev_warn = m_warn.eval(Tier::Complex).unwrap();
    assert!(
        ev_warn.warnings.iter().any(|w| w.contains("overlaps Hole region 'via'") && w.contains("air")),
        "expected filled-hole warning, got {:?}",
        ev_warn.warnings
    );

    // Proper difference subtracting the hole -> zero filled-hole warnings
    let mut m_ok = Model::new_2d();
    let box_ok = m_ok.rect("box", (0.0, 0.0), (10.0, 10.0));
    let hole_ok = m_ok.rect("hole", (3.0, 3.0), (7.0, 7.0));
    let air_sub = m_ok.difference("air_sub", box_ok, &[hole_ok]);
    m_ok.overlay_full(&[("via", hole_ok, RegionKind::Hole, None), ("air", air_sub, RegionKind::Material, None)], &[]);
    let ev_ok = m_ok.eval(Tier::Complex).unwrap();
    assert!(
        !ev_ok.warnings.iter().any(|w| w.contains("overlaps Hole region")),
        "unexpected filled-hole warning: {:?}",
        ev_ok.warnings
    );
}
