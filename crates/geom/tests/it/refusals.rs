// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! The refusal catalogue: everything the kernel declines to decide or build is an `Err` whose message names the features involved
//! and says what to change. One case per refusal; nothing here may panic.

use geom::error::GeomErrorKind;
use geom::eval::Tier;
use geom::model::*;
use geom::select::Selector;
use std::f64::consts::PI;

fn refused(m: &Model) -> String {
    m.eval(Tier::Complex).err().expect("expected a refusal").0
}

fn two_d(build: impl FnOnce(&mut Model) -> Vec<(&'static str, FeatureId)>) -> String {
    let mut m = Model::new_2d();
    let r = build(&mut m);
    m.overlay(&r);
    refused(&m)
}

fn three_d(build: impl FnOnce(&mut Model) -> Vec<(&'static str, FeatureId)>) -> String {
    let mut m = Model::new_3d();
    let r = build(&mut m);
    m.overlay(&r);
    refused(&m)
}

#[test]
fn undecidable_geometry_2d() {
    // tangent contact of two shapes
    let e = two_d(|m| {
        let a = m.rect("plate", (0.0, 0.0), (2.0, 1.0));
        let b = m.circle("disc", (1.7, 0.5), 0.3);
        vec![("a", a), ("b", b)]
    });
    assert!(e.contains("plate.right") && e.contains("disc.edge") && e.contains("tangentially"), "{e}");
    // nearly, but not exactly, coincident edges
    let e = two_d(|m| {
        let a = m.rect("left", (0.0, 0.0), (1.0, 1.0));
        let b = m.rect("right", (1.0 + 5e-8, 0.0), (2.0, 1.0));
        vec![("a", a), ("b", b)]
    });
    assert!(e.contains("close") && (e.contains("left") || e.contains("right")), "{e}");
    // a corner that nearly touches an edge
    let e = two_d(|m| {
        let a = m.rect("base", (0.0, 0.0), (2.0, 1.0));
        let b = m.rect("tab", (0.5, 1.0 + 5e-8), (1.0, 2.0));
        vec![("a", a), ("b", b)]
    });
    assert!(e.contains("tab") && e.contains("base"), "{e}");
    // a profile that crosses itself
    let e = two_d(|m| {
        let a = m.polygon("bow", &[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.5, -1.0)]);
        vec![("a", a)]
    });
    assert!(e.contains("bow") && e.contains("crosses itself"), "{e}");
    // a sliver thinner than the smallest distinguishable feature
    let e = two_d(|m| {
        let a = m.rect("big", (0.0, 0.0), (10.0, 10.0));
        let b = m.rect("hair", (1.0, 1.0), (1.0 + 1e-10, 9.0));
        vec![("a", a), ("b", b)]
    });
    assert!(e.contains("hair") && (e.contains("thick") || e.contains("shorter")), "{e}");
}

#[test]
fn invalid_input_names_the_input() {
    let e = two_d(|m| {
        let a = m.rect("r", (0.0, 0.0), (0.0, 1.0));
        vec![("a", a)]
    });
    assert!(e.contains("Rect 'r'") && e.contains("width"), "{e}");
    let e = two_d(|m| {
        let a = m.circle("c", (0.0, 0.0), f64::NAN);
        vec![("a", a)]
    });
    assert!(e.contains("radius of feature 'c'"), "{e}");
    let e = two_d(|m| {
        m.param("w", "1/0");
        let a = m.rect("r", (0.0, 0.0), ("w", 1.0));
        vec![("a", a)]
    });
    assert!(e.contains("parameter 'w'"), "{e}");
    let e = two_d(|m| {
        let a = m.rect("r", (0.0, 0.0), ("nope + 1", 1.0));
        vec![("a", a)]
    });
    assert!(e.contains("unknown name 'nope'"), "{e}");
    let e = two_d(|m| {
        let a = m.circle("h", (0.0, 0.0), 0.1);
        let p = m.linear_pattern("p", a, (1.0, 0.0, 0.0), 2.5);
        vec![("a", p)]
    });
    assert!(e.contains("Pattern 'p'") && e.contains("whole number"), "{e}");
    let e = two_d(|m| {
        let a = m.rounded_rect("rr", (0.0, 0.0), (1.0, 1.0), 0.8);
        vec![("a", a)]
    });
    assert!(e.contains("RoundedRect 'rr'"), "{e}");
    // list structure
    let mut m = Model::new_2d();
    let a = m.rect("same", (0.0, 0.0), (1.0, 1.0));
    m.rect("same", (2.0, 0.0), (3.0, 1.0));
    m.overlay(&[("a", a)]);
    assert!(refused(&m).contains("two features are named 'same'"));
    let mut m = Model::new_2d();
    m.rect("bad.name", (0.0, 0.0), (1.0, 1.0));
    assert!(refused(&m).contains("reserved"));
    let mut m = Model::new_2d();
    let a = m.rect("a", (0.0, 0.0), (1.0, 1.0));
    m.overlay(&[("a", a)]);
    m.push("second", Op::Overlay { regions: vec![], pins: vec![], naming: NameScheme::Feature });
    assert!(refused(&m).contains("only one Overlay"));
    let m = Model::new_2d();
    assert!(refused(&m).contains("no Overlay"));
    let mut l = FeatureList::new(2);
    l.features.push(Feature {
        id: 1,
        name: "u".into(),
        op: Op::Union { ids: vec![2] },
        suppressed: false,
        origin: Origin::Code,
        tags: vec![],
    });
    assert!(l.validate().unwrap_err().0.contains("does not come before"));
}

#[test]
fn unsupported_3d_content_is_refused_with_the_remedy() {
    let e = three_d(|m| {
        let a = m.rect("flat", (0.0, 0.0), (1.0, 1.0));
        vec![("a", a)]
    });
    assert!(e.contains("must be the input of an Extrude"), "{e}");
    let mut m = Model::new_2d();
    let b = m.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    m.overlay(&[("b", b)]);
    assert!(refused(&m).contains("3D solid"));
    // Phase 2A Option 1.5: transverse slanted cut of a curved prism now evaluates cleanly via plc3.
    let mut m = Model::new_3d();
    let a = m.cylinder("pin", (0.0, 0.0, 0.0), 0.5, 1.0);
    m.overlay(&[("a", a)]);
    m.cut("slant", (0.4, 0.0, 1.0), 0.5, Keep::Below);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let v_half = PI * 0.25 * 0.5;
    assert!((ev.volume(0) - v_half).abs() / v_half < 5e-3, "got {}", ev.volume(0));

    // Rim-tangent slanted cut (x + z = 0.5 touches (0.5, 0, 0) and (-0.5, 0, 1)) still refuses as grazing tangency.
    let mut m_tan = Model::new_3d();
    let a_tan = m_tan.cylinder("pin", (0.0, 0.0, 0.0), 0.5, 1.0);
    m_tan.overlay(&[("a", a_tan)]);
    m_tan.cut("slant_tan", (1.0, 0.0, 1.0), 0.5, Keep::Below);
    assert_eq!(m_tan.eval(Tier::Complex).err().unwrap().kind(), GeomErrorKind::ToleranceOrGraze);

    // Phase 2A Option 1.5: cylinders along different axes in one model now evaluate cleanly via plc3.
    let mut m = Model::new_3d();
    let a = m.cylinder_along("along_x", Axis::X, (0.0, 0.0, 0.0), 0.5, 1.0);
    let b = m.cylinder("along_z", (3.0, 0.0, 0.0), 0.5, 1.0);
    m.overlay(&[("a", a), ("b", b)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let v_cyl = PI * 0.25 * 1.0;
    assert!((ev.volume(0) - v_cyl).abs() / v_cyl < 5e-3);
    assert!((ev.volume(1) - v_cyl).abs() / v_cyl < 5e-3);

    // Phase 2A Option 1.5: tilted cylinder now evaluates cleanly via plc3.
    let mut m = Model::new_3d();
    let a = m.cylinder("pin", (0.0, 0.0, 0.0), 0.5, 1.0);
    let t = m.push(
        "tilt",
        Op::Transform {
            input: a,
            steps: vec![TStep::Rotate { axis: Axis::X, deg: 10.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] }],
        },
    );
    m.overlay(&[("a", t)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    assert!((ev.volume(0) - v_cyl).abs() / v_cyl < 5e-3);

    // z levels that are almost, but not exactly, equal
    let e = three_d(|m| {
        let a = m.box_("low", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let b = m.box_("high", (0.0, 0.0, 1.0 + 3e-8), (1.0, 1.0, 2.0));
        vec![("a", a), ("b", b)]
    });
    assert!(e.contains("z levels") && e.contains("low") && e.contains("high"), "{e}");
}

#[test]
fn curved_bodies_that_touch_something_are_refused() {
    // Phase 2A Option 1.5: transverse crossings of curved bodies & standalone curved solids now evaluate cleanly via plc3.
    let mut m = Model::new_3d();
    let b = m.box_("box", (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
    let s = m.sphere("ball", (1.0, 1.0, 1.9), 0.5);
    m.overlay(&[("a", b), ("b", s)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let v_ball = 4.0 / 3.0 * PI * 0.125;
    assert!((ev.volume(1) - v_ball).abs() / v_ball < 1e-2);

    let mut m = Model::new_3d();
    let b = m.box_("box", (0.0, 0.0, 0.0), (6.0, 6.0, 6.0));
    let s1 = m.sphere("s1", (2.0, 3.0, 3.0), 1.0);
    let s2 = m.sphere("s2", (3.0, 3.0, 3.0), 1.0);
    m.overlay(&[("a", b), ("b", s1), ("c", s2)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let v_sph = 4.0 / 3.0 * PI;
    let v_lens = 5.0 * PI / 12.0;
    assert!((ev.volume(2) - v_sph).abs() / v_sph < 1e-2);
    assert!((ev.volume(1) - (v_sph - v_lens)).abs() / (v_sph - v_lens) < 1e-2);

    let mut m = Model::new_3d();
    let b = m.box_("box", (0.0, 0.0, 0.0), (6.0, 6.0, 6.0));
    let t = m.torus("ring", (3.0, 3.0, 3.0), 1.0, 0.3);
    let s = m.sphere("ball", (3.0, 3.0, 3.0), 0.5);
    m.overlay(&[("a", b), ("b", t), ("c", s)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let v_tor = 2.0 * PI * PI * 1.0 * 0.09;
    assert!((ev.volume(1) - v_tor).abs() / v_tor < 2e-2);
    assert!((ev.volume(2) - v_ball).abs() / v_ball < 1e-2);

    let mut m = Model::new_3d();
    let s = m.torus("alone", (0.0, 0.0, 0.0), 1.0, 0.25);
    m.overlay(&[("a", s)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let v_alone = 2.0 * PI * PI * 1.0 * 0.0625;
    assert!((ev.volume(0) - v_alone).abs() / v_alone < 2e-2);

    // True validity error: torus with minor >= major is still refused.
    let e = three_d(|m| {
        let t = m.torus("fat", (0.0, 0.0, 0.0), 1.0, 1.5);
        vec![("a", t)]
    });
    assert!(e.contains("Torus 'fat'"), "{e}");

    // Algebraic grazing tangency STILL refuses cleanly via ssi_tier1!
    let mut mg1 = Model::new_3d();
    let b = mg1.box_("box", (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
    let s = mg1.sphere("tan_ball", (1.0, 1.0, 1.5), 0.5); // tangent to box.zmax (z = 2.0)
    mg1.overlay(&[("a", b), ("b", s)]);
    let err1 = mg1.eval(Tier::Complex).err().expect("tangent sphere-plane must refuse");
    assert_eq!(err1.kind(), GeomErrorKind::ToleranceOrGraze, "unexpected error: {err1}");

    let mut mg2 = Model::new_3d();
    let b = mg2.box_("box", (0.0, 0.0, 0.0), (6.0, 6.0, 6.0));
    let s1 = mg2.sphere("s1", (2.0, 3.0, 3.0), 1.0);
    let s2 = mg2.sphere("s2", (4.0, 3.0, 3.0), 1.0); // externally tangent at (3, 3, 3)
    mg2.overlay(&[("a", b), ("b", s1), ("c", s2)]);
    let err2 = mg2.eval(Tier::Complex).err().expect("tangent sphere-sphere must refuse");
    assert_eq!(err2.kind(), GeomErrorKind::ToleranceOrGraze, "unexpected error: {err2}");
}

#[test]
fn labels_selectors_and_periodic_pairs() {
    // two regions pinned to one label
    let mut m = Model::new_2d();
    let a = m.rect("a", (0.0, 0.0), (1.0, 1.0));
    let b = m.rect("b", (2.0, 0.0), (3.0, 1.0));
    m.overlay_defs(
        vec![
            RegionDef { name: "A".into(), input: a, kind: RegionKind::Material, pinned_id: Some(1) },
            RegionDef { name: "B".into(), input: b, kind: RegionKind::Material, pinned_id: Some(1) },
        ],
        vec![],
    );
    let ev = m.eval(Tier::Complex).unwrap();
    assert!(ev.label_map().unwrap_err().0.contains("both pinned to the domain label 1"));
    // a pin that matches nothing
    let mut m = Model::new_2d();
    let a = m.rect("a", (0.0, 0.0), (1.0, 1.0));
    m.overlay_full(&[("A", a, RegionKind::Material, None)], &[("name(nothing.here)", 5)]);
    assert!(m.eval(Tier::Complex).unwrap().label_map().unwrap_err().0.contains("matches nothing"));
    // mixed entity kinds, unknown terms and an id inside a pin
    let mut m = Model::new_2d();
    let a = m.rect("a", (0.0, 0.0), (1.0, 1.0));
    m.overlay(&[("A", a)]);
    let ev = m.eval(Tier::Complex).unwrap();
    assert!(ev.resolve(&Selector::parse("region(A) | outer").unwrap()).unwrap_err().0.contains("cannot combine"));
    assert!(Selector::parse("frobnicate(a)").unwrap_err().0.contains("unknown selector term"));
    // empty selectors are warnings, not errors
    assert!(!ev.resolve(&Selector::parse("name(none)").unwrap()).unwrap().warnings.is_empty());
    // a periodic pair that is not a translation of itself
    let mut m = Model::new_2d();
    let a = m.rect("cell", (0.0, 0.0), (1.0, 2.0));
    m.overlay(&[("cell", a)]);
    m.periodic("per", Selector::Name("cell.left".into()), Selector::Name("cell.right".into()), (1.0, 0.5, 0.0));
    assert!(refused(&m).contains("Periodic 'per'"));
}

#[test]
fn consecutive_duplicate_polygon_vertex_is_refused() {
    let mut m = Model::new_2d();
    let poly = m.polygon("dup", &[(0.0, 0.0), (2.0, 0.0), (2.0, 0.0), (1.0, 2.0)]);
    m.overlay(&[("dup", poly)]);
    let err = refused(&m);
    assert!(err.contains("Polygon 'dup'") && err.contains("duplicate"), "unexpected error: {err}");

    let mut m3 = Model::new_3d();
    let prof = m3.polygon("dup3", &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (1.0, 1.0)]);
    let ex = m3.extrude_along("ex", Axis::Z, prof, 0.0, 1.0);
    m3.overlay(&[("ex", ex)]);
    let err3 = refused(&m3);
    assert!(err3.contains("Polygon 'dup3'") && err3.contains("duplicate"), "unexpected error: {err3}");
}

#[test]
fn ops_on_sheets_are_refused_with_helpful_message() {
    // 1. Even an unreferenced Transform(Sheet) must be refused instead of silently ignored.
    let mut m = Model::new_3d();
    let box_ = m.box_("cav", (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0));
    let prof = m.rect("pad", (-0.5, -0.5), (0.5, 0.5));
    let sh = m.sheet("sh", prof, 0.0);
    let _bad_tr = m.transform(
        "rot_sh",
        sh,
        vec![TStep::Rotate { axis: Axis::X, deg: 90.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] }],
    );
    m.overlay(&[("cav", box_)]);
    let err = refused(&m);
    assert!(err.contains("Sheet 'sh'") && err.contains("inside Sheet"), "unexpected error: {err}");

    // 2. Unused Pattern(Sheet) or Union(Sheet) in 2D also fails cleanly.
    let mut m2 = Model::new_2d();
    let bg = m2.rect("bg", (0.0, 0.0), (10.0, 5.0));
    let seg = m2.segment("seg", (1.0, 1.0), (3.0, 1.0));
    let sh2 = m2.sheet("sh2", seg, 0.0);
    let _pat = m2.linear_pattern("pat_sh", sh2, (1.0, 0.0, 0.0), 3.0);
    m2.overlay(&[("bg", bg)]);
    let err2 = refused(&m2);
    assert!(err2.contains("Sheet 'sh2'"), "unexpected error: {err2}");
}
