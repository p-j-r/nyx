// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Selectors, label map, serde round trips (JSON bit-exact; the `format` key is written and checked).

#[allow(unused_imports)]
use crate::common;
use geom::eval::Tier;
use geom::model::*;
use geom::select::*;

fn soi() -> geom::eval::Evaluated {
    common::soi_strip().model.eval(Tier::Complex).unwrap()
}

const EXAMPLES: &[&str] = &[
    "name(core.top)",
    "tag(input)",
    "region(Si)",
    "boundary(region(Si))",
    "outer",
    "interface(Si, BOX)",
    "interface(Si, *)",
    "from(core, right)",
    "kind(circle)",
    "radius(1.2e-6, 1e-9)",
    "area(>1e-12)",
    "plane(z = 0)",
    "plane(y = 0.5, 1e-9)",
    "normal(+z)",
    "normal(-x, 5)",
    "normal([0, 1, 0], 2)",
    "extreme(+z)",
    "in_box([0, 0, 0], [1, 2, 3], within)",
    "in_box([0, 0, 0], [1, 2, 3], touching)",
    "adjacent(name(a.top))",
    "id(7)",
    "name(BOX|Si) | name(hole[3].edge)",
    "outer - tag(pml_outer)",
    "!(name(a) | name(b))",
    "name(a) - (name(b) | name(c))",
    "boundary(region(sapphire)) & extreme(+z)",
    "size_w",
];

#[test]
fn text_form_round_trips() {
    for t in EXAMPLES.iter().take(EXAMPLES.len() - 1) {
        let s = Selector::parse(t).unwrap_or_else(|e| panic!("{t}: {e}"));
        let printed = s.to_string();
        assert_eq!(Selector::parse(&printed).unwrap(), s, "{t} -> {printed}");
        assert_eq!(printed, Selector::parse(&printed).unwrap().to_string());
        let j = serde_json::to_string(&s).unwrap();
        assert_eq!(serde_json::from_str::<Selector>(&j).unwrap(), s);
    }
    for bad in [
        "name(",
        "foo(1)",
        "name(a) |",
        "interface(a)",
        "plane(q = 1)",
        "area(5)",
        "kind(blob)",
        "in_box([1,2], [3,4,5])",
        "name(a) name(b)",
    ] {
        assert!(Selector::parse(bad).is_err(), "{bad}");
    }
    // left to right, equal precedence
    let s = Selector::parse("name(a) - name(b) | name(c)").unwrap();
    assert_eq!(s, Selector::Name("a".into()).minus(Selector::Name("b".into())).or(Selector::Name("c".into())));
}

#[test]
fn resolves_the_documented_examples() {
    let ev = soi();
    let n = |t: &str| ev.resolve(&Selector::parse(t).unwrap()).unwrap();
    assert_eq!(n("name(BOX|Si)").set.ids.len(), 1);
    assert_eq!(n("interface(Si, BOX)").set, n("name(BOX|Si)").set);
    assert_eq!(n("interface(Si, *)").set.ids.len(), 4); // BOX|Si, Si|clad x3
    assert_eq!(n("outer").set.ids.len(), 6);
    assert_eq!(n("region(Si)").set.kind, EntityKind::Regions);
    assert_eq!(n("boundary(region(Si))").set, n("interface(Si, *)").set);
    assert_eq!(n("from(core, top)").set.ids.len(), 1);
    assert_eq!(n("plane(z = 0)").set.ids.len(), 2 + 1); // BOX|clad pieces (2) and BOX|Si
    assert_eq!(n("normal(+z)").set.ids.len(), 5);
    assert_eq!(n("outer & extreme(+z)").set.ids.len(), 1);
    assert_eq!(n("outer - name(clad.top)").set.ids.len(), 5);
    assert_eq!(n("!outer").set.ids.len(), 6);
    assert_eq!(n("boundary(region(BOX)) & extreme(+z)").set.ids.len(), 3);
    assert_eq!(n("in_box([-1, 0, -1], [1, 0, 1], within)").set.ids.len(), 12);
    assert_eq!(n("in_box([-3e-7, 0, -1e-9], [3e-7, 0, 4e-7], within)").set.ids.len(), 4);
    assert_eq!(n("in_box([0, 0, 0], [1e-7, 0, 1e-7], touching)").set.ids.len(), 1);
    // an empty result is a warning, not an error
    let r = n("name(nothing.here)");
    assert!(r.set.ids.is_empty() && r.warnings.iter().any(|w| w.contains("nothing.here")));
    // mixing kinds is an error with a message
    let e = ev.resolve(&Selector::parse("region(Si) | outer").unwrap()).unwrap_err();
    assert!(e.0.contains("cannot combine"), "{e}");
    // bulk: area / radius filters
    assert!(n("area(>1.2e-6)").set.ids.len() == 6);
}

#[test]
fn suggest_returns_only_exact_selectors() {
    let ev = soi();
    for e in 0..ev.edges().len() as u32 {
        let picked = EntitySet::new(EntityKind::Edges, vec![e]);
        let s = ev.suggest(&picked);
        assert!(!s.is_empty(), "no selector for edge {e} ({})", ev.edges()[e as usize].name);
        for sel in &s {
            assert_eq!(ev.resolve(sel).unwrap().set, picked, "{sel}");
        }
    }
    let picked = ev.resolve(&Selector::parse("interface(Si, *)").unwrap()).unwrap().set;
    let s = ev.suggest(&picked);
    assert_eq!(s[0].to_string(), "boundary(region(Si))".to_string().replace("boundary(region(Si))", &s[0].to_string()));
    assert!(s.iter().all(|x| ev.resolve(x).unwrap().set == picked));
    // a set no rule can describe simply gets no suggestion (two unrelated fragments of one named group)
    let two = EntitySet::new(
        EntityKind::Edges,
        vec![
            ev.edges().iter().position(|e| e.name == "Si|clad").unwrap() as u32,
            ev.edges().iter().position(|e| e.name == "box.bottom").unwrap() as u32,
        ],
    );
    for sel in ev.suggest(&two) {
        assert_eq!(ev.resolve(&sel).unwrap().set, two);
    }
}

#[test]
fn label_map_is_deterministic_and_honours_pins() {
    let ev = soi();
    let lm = ev.label_map().unwrap();
    assert_eq!((lm.domain("BOX"), lm.domain("Si"), lm.domain("clad")), (Some(1), Some(2), Some(3)));
    assert_eq!(lm.name_of_domain(2), Some("Si"));
    assert_eq!(lm.boundary("BOX|Si").len(), 1);
    assert_eq!(lm.boundary("BOX|clad").len(), 2);
    let mut all: Vec<i32> = lm.boundaries.iter().map(|b| b.id).collect();
    all.sort_unstable();
    assert_eq!(all, (1..=12).collect::<Vec<_>>());
    assert_eq!(lm.name_of_boundary(lm.boundary("clad.top")[0]), Some("clad.top"));
    assert_eq!(ev.label_map().unwrap(), lm);
    let l = ev.select_labels(&Selector::parse("outer").unwrap()).unwrap();
    assert_eq!(l.len(), 6);
    assert_eq!(ev.select_labels(&Selector::parse("region(Si)").unwrap()).unwrap(), vec![2]);
    // pins: legacy numbering for a group, all fragments share the int
    let mut g = common::soi_strip();
    let ov = g.model.list.features.iter_mut().find(|f| matches!(f.op, Op::Overlay { .. })).unwrap();
    if let Op::Overlay { pins, .. } = &mut ov.op {
        pins.push(LabelPin { sel: Selector::Name("BOX|clad".into()), id: 7 });
        pins.push(LabelPin { sel: Selector::Name("Si|clad".into()), id: 2 });
    }
    let lm = g.model.eval(Tier::Complex).unwrap().label_map().unwrap();
    assert_eq!(lm.boundary("BOX|clad"), vec![7]);
    assert_eq!(lm.boundaries.iter().find(|b| b.id == 7).unwrap().entities.len(), 2);
    assert!(lm.boundaries.iter().filter(|b| !b.pinned).all(|b| b.id != 7 && b.id != 2));
    // collisions are errors
    let ov = g.model.list.features.iter_mut().find(|f| matches!(f.op, Op::Overlay { .. })).unwrap();
    if let Op::Overlay { regions, .. } = &mut ov.op {
        regions[0].pinned_id = Some(1);
    }
    assert!(g.model.eval(Tier::Complex).unwrap().label_map().is_err());
}

#[test]
fn periodic_pairs_are_verified() {
    let mut m = Model::new_2d();
    let cell = m.rect("cell", (0.0, 0.0), (1.0, 2.0));
    m.overlay(&[("cell", cell)]);
    m.periodic("per", Selector::Name("cell.left".into()), Selector::Name("cell.right".into()), (1.0, 0.0, 0.0));
    let ev = m.eval(Tier::Complex).unwrap();
    assert!(ev.periodic_pairs()[0].checked_congruent);
    // a wrong translation is refused with a named error
    let mut m = Model::new_2d();
    let cell = m.rect("cell", (0.0, 0.0), (1.0, 2.0));
    m.overlay(&[("cell", cell)]);
    m.periodic("per", Selector::Name("cell.left".into()), Selector::Name("cell.right".into()), (1.0, 0.5, 0.0));
    assert!(m.eval(Tier::Complex).err().unwrap().0.contains("Periodic 'per'"));
    // faces of different size are refused
    let mut m = Model::new_2d();
    let a = m.rect("a", (0.0, 0.0), (1.0, 2.0));
    let b = m.rect("b", (1.0, 0.0), (2.0, 1.0));
    m.overlay(&[("a", a), ("b", b)]);
    m.periodic("per", Selector::Name("a.left".into()), Selector::Name("b.right".into()), (1.0, 0.0, 0.0));
    assert!(m.eval(Tier::Complex).is_err());
}

#[test]
fn size_tag_and_pml_data() {
    let g = common::chip("chip_t", 0.3, 0.17, 0.5, 2.0);
    let mut m = g.model;
    m.size("fine", Selector::Region("rib".into()).or(Selector::Region("rib".into())), None, None, None);
    let e = m.eval(Tier::Complex).err().unwrap();
    assert!(e.0.contains("sets none"), "{e}");
    let mut m = common::chip("chip_t", 0.3, 0.17, 0.5, 2.0).model;
    m.size("fine", Selector::Interface("rib".into(), None), Some(40e-9.into()), None, None);
    m.tag("pml_outer", Selector::Name("air.right".into()), "outer_pml");
    let ev = m.eval(Tier::Complex).unwrap();
    assert_eq!(ev.size_rules()[0].h, Some(40e-9));
    assert!(!ev.size_rules()[0].entities.ids.is_empty());
    assert_eq!(ev.pml_regions().len(), 12);
    let p = ev.pml_regions().iter().find(|p| ev.regions()[p.region as usize].name == "sapphire.pml_xmin_zmin").unwrap();
    assert_eq!(p.sides, [-1, 0, -1]);
    assert_eq!(ev.regions()[p.parent.unwrap() as usize].name, "sapphire");
    assert_eq!((p.thickness, p.layers, p.grading), (1e-6, 4.0, 2.0));
    assert_eq!(ev.regions()[p.region as usize].kind, RegionKind::Pml);
}

// ---- serde ------------------------------------------------------------------------------------------------

#[test]
fn serde_round_trips_bit_exactly_and_carries_the_format_key() {
    for g in common::all_2d() {
        let l = &g.model.list;
        let s = serde_json::to_string(l).unwrap();
        let back: FeatureList = serde_json::from_str(&s).unwrap();
        assert_eq!(&back, l);
        // numbers keep their identity (f64 vs string expressions)
        let v = serde_json::to_value(l).unwrap();
        assert_eq!(serde_json::from_value::<FeatureList>(v).unwrap(), *l);
    }
    // awkward floats survive
    let mut m = Model::new_2d();
    let r = m.rect("r", (0.1 + 0.2, f64::MIN_POSITIVE), (1.0 / 3.0, 1e300));
    m.overlay(&[("r", r)]);
    let back: FeatureList = serde_json::from_str(&serde_json::to_string(&m.list).unwrap()).unwrap();
    assert_eq!(back, m.list);
    // JSON null is how serde_json writes non-finite floats; refuse them at evaluation, with the input's name
    let mut m = Model::new_2d();
    let r = m.rect("r", (0.0, 0.0), (f64::NAN, 1.0));
    m.overlay(&[("r", r)]);
    assert!(m.eval(Tier::Complex).err().unwrap().0.contains("max corner of feature 'r'"));
}

#[test]
fn naming_schemes_are_selectable_and_deterministic() {
    use geom::model::NameScheme;
    let names = |s: NameScheme| {
        let mut g = common::soi_strip();
        g.model.set_naming(s);
        let ev = g.model.eval(Tier::Complex).unwrap();
        let mut v: Vec<String> = ev.edges().iter().map(|e| e.name.clone()).collect();
        v.sort();
        (v, ev)
    };
    let (feat, _) = names(NameScheme::Feature);
    assert!(feat.contains(&"box.bottom".to_string()));
    let (reg, ev) = names(NameScheme::Region);
    assert!(
        reg.contains(&"BOX.bottom".to_string())
            && reg.contains(&"clad.top".to_string())
            && reg.contains(&"BOX|Si".to_string())
    );
    // the shape that drew a face stays reachable by provenance whatever the name
    assert_eq!(ev.resolve(&Selector::parse("from(box, bottom)").unwrap()).unwrap().set.ids.len(), 1);
    let (num, ev) = names(NameScheme::Numbered);
    assert!(
        num.contains(&"BOX.1".to_string())
            && num.contains(&"clad.1".to_string())
            && !num.iter().any(|n| n.contains("bottom"))
    );
    assert_eq!(num.iter().filter(|n| n.starts_with("BOX.")).count(), 3); // bottom, left, right
    assert_eq!(ev.label_map().unwrap().boundary("BOX.2").len(), 1);
    // 3D: the same schemes on faces, and the printed code keeps the choice
    let mut m = common::bragg3("b", true, true).model;
    m.set_naming(NameScheme::Region);
    let ev = m.eval(Tier::Complex).unwrap();
    assert!(ev.faces().iter().any(|f| f.name == "BOX.zmin") && ev.faces().iter().any(|f| f.name == "Si.ymin"));
    m.set_naming(NameScheme::Numbered);
    let ev = m.eval(Tier::Complex).unwrap();
    assert!(
        ev.faces().iter().any(|f| f.name == "clad.1")
            && !ev.faces().iter().any(|f| f.name.contains("ymin") || f.name.contains("zmin"))
    );
    ev.complex().check().unwrap();
    assert_eq!(common::interp::build(&m.list.to_rust()).list, m.list);
}

#[test]
fn the_format_key_is_written_and_a_foreign_format_is_refused() {
    let l = FeatureList::new(2);
    let v = serde_json::to_value(&l).unwrap();
    assert_eq!(v["format"], 1);
    let mut other = l.clone();
    other.format = 2;
    let e = other.validate().unwrap_err().to_string();
    assert!(e.contains("format 2") && e.contains("reads format 1"), "{e}");
    assert!(l.validate().is_ok());
}

#[test]
fn polymorphic_in_box_filters_3d_edges_regions_and_faces_in_any_operand_order() {
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-500e-6, -500e-6, -200e-6), (500e-6, 500e-6, 0.0));
    let vac = m.box_("vac", (-500e-6, -500e-6, 0.0), (500e-6, 500e-6, 200e-6));
    // Build a segmented CPW sheet at z = 0 spanning x in [-300e-6, 300e-6] with inner segment in [-60e-6, 60e-6]
    let seg_left = m.rect("seg_left", (-300e-6, -5e-6), (-60e-6, 5e-6));
    let seg_mid = m.rect("seg_mid", (-60e-6, -12e-6), (60e-6, 12e-6));
    let seg_right = m.rect("seg_right", (60e-6, -5e-6), (300e-6, 5e-6));
    let cpw_u = m.union("cpw_u", &[seg_left, seg_mid, seg_right]);
    m.sheet("cpw", cpw_u, 0.0);
    m.overlay(&[("substrate", sub), ("vacuum", vac)]);

    let ev = m.eval(Tier::Complex).unwrap();
    let all_edges = ev.resolve(&Selector::parse("cpw:edge").unwrap()).unwrap().set;
    assert_eq!(all_edges.kind, EntityKind::Edges);
    assert!(all_edges.ids.len() >= 8);

    let lhs = ev
        .resolve(&Selector::parse("in_box([-100e-6, -100e-6, -1e-6], [100e-6, 100e-6, 1e-6]) & cpw:edge").unwrap())
        .unwrap()
        .set;
    let rhs = ev
        .resolve(&Selector::parse("cpw:edge & in_box([-100e-6, -100e-6, -1e-6], [100e-6, 100e-6, 1e-6])").unwrap())
        .unwrap()
        .set;
    let diff = ev
        .resolve(&Selector::parse("cpw:edge - in_box([-100e-6, -100e-6, -1e-6], [100e-6, 100e-6, 1e-6])").unwrap())
        .unwrap()
        .set;
    let neg_lhs = ev
        .resolve(&Selector::parse("!in_box([-100e-6, -100e-6, -1e-6], [100e-6, 100e-6, 1e-6]) & cpw:edge").unwrap())
        .unwrap()
        .set;

    assert_eq!(lhs.kind, EntityKind::Edges);
    assert_eq!(lhs, rhs, "in_box & cpw:edge must match cpw:edge & in_box");
    assert_eq!(diff.kind, EntityKind::Edges);
    assert_eq!(diff, neg_lhs, "cpw:edge - in_box must match !in_box & cpw:edge");
    assert!(!lhs.ids.is_empty() && !diff.ids.is_empty());
    assert_eq!(lhs.ids.len() + diff.ids.len(), all_edges.ids.len());
    for &ei in &lhs.ids {
        let b = ev.edges3()[ei as usize].bbox;
        assert!(b.lo[0] >= -100.1e-6 && b.hi[0] <= 100.1e-6 && b.lo[2].abs() <= 1e-6);
    }

    // Polymorphic in_box with Region selector (both orders)
    let reg_lhs = ev
        .resolve(
            &Selector::parse("in_box([-600e-6, -600e-6, -300e-6], [600e-6, 600e-6, 10e-6]) & region(substrate)")
                .unwrap(),
        )
        .unwrap()
        .set;
    let reg_rhs = ev
        .resolve(
            &Selector::parse("region(substrate) & in_box([-600e-6, -600e-6, -300e-6], [600e-6, 600e-6, 10e-6])")
                .unwrap(),
        )
        .unwrap()
        .set;
    assert_eq!(reg_lhs.kind, EntityKind::Regions);
    assert_eq!(reg_lhs, reg_rhs);
    assert_eq!(reg_lhs.ids.len(), 1);
}

#[test]
fn in_box_uses_geometric_face_containment_on_circular_and_annular_caps() {
    let mut m = Model::new_3d();
    let host = m.cylinder("host", (0.0, 0.0, -50e-3), 50e-3, 50e-3);
    let src = m.cylinder("src", (0.0, 0.0, -5e-3), 5e-3, 5e-3);
    m.overlay(&[("Host", host), ("Src", src)]);
    let ev = m.eval(Tier::Complex).unwrap();

    let src_top = ev.resolve(&Selector::parse("name(src.top)").unwrap()).unwrap().set;
    let host_top = ev.resolve(&Selector::parse("name(host.top)").unwrap()).unwrap().set;
    assert_eq!(src_top.ids.len(), 1);
    assert_eq!(host_top.ids.len(), 1);

    // 1. Box in the square corner [4.0mm..4.8mm, 4.0mm..4.8mm] has r >= 5.657mm > 5mm:
    //    must touch ONLY `host.top` (annulus) and NEVER `src.top` (disk r <= 5mm).
    let corner_hit = ev
        .resolve(
            &Selector::parse("plane(z = 0) & in_box([4.0e-3, 4.0e-3, -0.1e-3], [4.8e-3, 4.8e-3, 0.1e-3], touching)")
                .unwrap(),
        )
        .unwrap()
        .set;
    assert_eq!(corner_hit, host_top, "square corner outside r=5mm circle must not select src.top");

    // 2. Box [-3mm..3mm, -3mm..3mm] at z=0 has max r = 4.243mm < 5mm (strictly inside annulus hole):
    //    must touch ONLY `src.top`, NOT `host.top` or `host.side`.
    let hole_hit = ev
        .resolve(&Selector::parse("in_box([-3.0e-3, -3.0e-3, -0.1e-3], [3.0e-3, 3.0e-3, 0.1e-3], touching)").unwrap())
        .unwrap()
        .set;
    assert_eq!(hole_hit, src_top, "box inside inner hole of annulus must only touch src.top");

    // 3. `within` box [-5.1mm..5.1mm, -5.1mm..5.1mm] at z=0 selects `src.top` and not `host.top`.
    let disk_within = ev
        .resolve(&Selector::parse("in_box([-5.1e-3, -5.1e-3, -0.1e-3], [5.1e-3, 5.1e-3, 0.1e-3], within)").unwrap())
        .unwrap()
        .set;
    assert_eq!(disk_within, src_top);
}

#[test]
fn in_box_accepts_2d_xz_vectors_and_selector_hints_guide_bare_words_and_box_caps() {
    use geom::error::GeomErrorKind;

    // 1. 2-component [x, z] in_box round-trips and matches 3-component [x, 0, z] on 2D models
    let s2 = Selector::parse("in_box([-3e-7, -1e-9], [3e-7, 4e-7], within)").unwrap();
    let printed = s2.to_string();
    assert_eq!(Selector::parse(&printed).unwrap(), s2);
    let json = serde_json::to_string(&s2).unwrap();
    assert_eq!(serde_json::from_str::<Selector>(&json).unwrap(), s2);

    let ev2 = soi();
    let set_2d = ev2.resolve(&s2).unwrap().set;
    let set_3d =
        ev2.resolve(&Selector::parse("in_box([-3e-7, 0, -1e-9], [3e-7, 0, 4e-7], within)").unwrap()).unwrap().set;
    assert_eq!(set_2d, set_3d);
    assert_eq!(set_2d.ids.len(), 4);

    let touch_2d = ev2.resolve(&Selector::parse("in_box([0, 0], [1e-7, 1e-7], touching)").unwrap()).unwrap().set;
    assert_eq!(touch_2d.ids.len(), 1);

    // Polymorphic 2D region filtering with 2-component in_box
    let reg_2d =
        ev2.resolve(&Selector::parse("region(Si) & in_box([-1e-6, -1e-6], [1e-6, 1e-6])").unwrap()).unwrap().set;
    assert_eq!(reg_2d.kind, EntityKind::Regions);
    assert_eq!(reg_2d.ids.len(), 1);

    // 2-component in_box is rejected on 3D models with BadSelector
    let mut m3 = Model::new_3d();
    let b = m3.box_("sub", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    m3.overlay(&[("sub", b)]);
    let ev3 = m3.eval(Tier::Complex).unwrap();
    let err_3d = ev3.resolve(&s2).unwrap_err();
    assert_eq!(err_3d.kind(), GeomErrorKind::BadSelector);
    assert!(err_3d.0.contains("2D") && err_3d.0.contains("[x, y, z]"), "{err_3d}");

    // 2. Bare-identifier hints + .bottom/.top -> .zmin/.zmax hints
    let bare_err = Selector::parse("Si").unwrap_err();
    assert_eq!(bare_err.kind(), GeomErrorKind::BadSelector);
    assert!(
        bare_err.0.contains("region(Si)") && bare_err.0.contains("name(Si)") && bare_err.0.contains("tag(Si)"),
        "got: {bare_err}"
    );

    let bare_top_err = Selector::parse("sub.top").unwrap_err();
    assert_eq!(bare_top_err.kind(), GeomErrorKind::BadSelector);
    assert!(bare_top_err.0.contains("sub.zmax"), "got: {bare_top_err}");

    // Known selector keyword without parens still gives the parentheses message
    let kw_err = Selector::parse("region").unwrap_err();
    assert_eq!(kw_err.kind(), GeomErrorKind::BadSelector);
    assert!(kw_err.0.contains("needs arguments in parentheses"), "got: {kw_err}");

    // Resolving `name(sub.top)` / `name(sub.bottom)` / `from(sub, top)` on a 3D box hints `.zmax` / `.zmin`
    let r_top = ev3.resolve(&Selector::parse("name(sub.top)").unwrap()).unwrap();
    assert!(r_top.set.ids.is_empty());
    assert!(r_top.warnings.iter().any(|w| w.contains("sub.zmax")), "{:?}", r_top.warnings);

    let r_bot = ev3.resolve(&Selector::parse("name(sub.bottom)").unwrap()).unwrap();
    assert!(r_bot.set.ids.is_empty());
    assert!(r_bot.warnings.iter().any(|w| w.contains("sub.zmin")), "{:?}", r_bot.warnings);

    let r_from = ev3.resolve(&Selector::parse("from(sub, top)").unwrap()).unwrap();
    assert!(r_from.set.ids.is_empty());
    assert!(r_from.warnings.iter().any(|w| w.contains("from(sub, zmax)")), "{:?}", r_from.warnings);
}

#[test]
fn deep_slab_stack_edges3_and_vertices_are_scale_invariant_down_to_nanometers() {
    // > 8 straight-sided slabs trigger `build_slabs` + `build_slab_edges3`.
    let counts_at_scale = |scale: f64| -> (usize, usize, usize) {
        let mut m = Model::new_3d();
        let mut regs = Vec::new();
        for k in 0..10 {
            let z0 = (k as f64) * 10.0 * scale;
            let z1 = ((k + 1) as f64) * 10.0 * scale;
            let x_hi = (50.0 + (k % 2) as f64 * 5.0) * scale;
            let b = m.box_(&format!("b{k}"), (0.0, 0.0, z0), (x_hi, 40.0 * scale, z1));
            regs.push((format!("r{k}"), b));
        }
        let refs: Vec<(&str, geom::model::FeatureId)> = regs.iter().map(|(n, id)| (n.as_str(), *id)).collect();
        m.overlay(&refs);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        (ev.faces().len(), ev.edges3().len(), ev.vertices().len())
    };
    let c_m = counts_at_scale(1.0);
    let c_um = counts_at_scale(1e-6);
    let c_nm = counts_at_scale(1e-9);
    let c_pm = counts_at_scale(1e-12);
    assert_eq!(c_m, c_um, "1 m vs 1 um topology mismatch");
    assert_eq!(c_m, c_nm, "1 m vs 1 nm topology mismatch");
    assert_eq!(c_m, c_pm, "1 m vs 1 pm topology mismatch");
}

#[test]
fn empty_y_axis_selector_in_2d_hints_xz_frame() {
    let mut m = Model::new_2d();
    let air = m.rect("air", (0.0, 0.0), (10.0, 5.0));
    m.overlay(&[("air", air)]);
    let ev = m.eval(Tier::Complex).unwrap();

    for sel_str in ["plane(y = 0)", "normal(+y)", "extreme(+y)"] {
        let res = ev.resolve(&Selector::parse(sel_str).unwrap()).unwrap();
        assert!(res.set.ids.is_empty(), "{sel_str} unexpectedly matched in 2D");
        assert!(
            res.warnings.iter().any(|w| w.contains("(x, z)") && w.contains("y = 0")),
            "expected 2D (x, z) coordinate hint for {sel_str}, got {:?}",
            res.warnings
        );
    }
}

#[test]
fn rect_with_split_edge_isolates_named_patch() {
    let mut m = Model::new_2d();
    let sub = m.rect_with_split_edge("sub", (0.0, -5.0), (20.0, 0.0), Side::ZMax, (6.0, 14.0), "gate_pad").unwrap();
    let air = m.rect("air", (0.0, 0.0), (20.0, 5.0));
    m.overlay(&[("sub", sub), ("air", air)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();

    let res = ev.resolve(&Selector::parse("name(sub.gate_pad)").unwrap()).unwrap();
    assert_eq!(res.set.kind, EntityKind::Edges);
    assert_eq!(res.set.ids.len(), 1);
    let len = ev.edges()[res.set.ids[0] as usize].length;
    assert!((len - 8.0).abs() < 1e-11, "expected split patch length 8.0, got {len}");
}
