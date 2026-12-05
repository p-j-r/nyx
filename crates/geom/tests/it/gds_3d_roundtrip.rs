// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 3C: hierarchy-cached GDSII -> 3D extruded stack import, binary `write_gds` -> `parse_gds` ->
//! `import_gds_bytes` round trips (boundaries, paths, `SREF`/`AREF`, pins), region / layer-stack export,
//! and a 1,000-pin x 1,000-polygon grid-indexed pin-matching scale test.

use geom::eval::Tier;
use geom::gds::{
    export_complex_to_gds, export_model_to_gds_bytes, import_gds_bytes, import_gds_library, import_gds_stack_bytes,
    import_gds_stack_library, parse_gds, write_gds, GdsAref, GdsBoundary, GdsCell, GdsImportOptions, GdsLayerKind,
    GdsLibrary, GdsPath, GdsSref, GdsStackImportOptions, GdsStackLayer, GdsText, GDS_EXPORT_LABEL_LAYER,
    GDS_MAX_XY_POINTS, STRANS_REFLECT_X,
};
use geom::model::Model;
use std::time::Instant;

const UM: f64 = 1e-6;

fn rel_close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * a.abs().max(b.abs()).max(1e-300)
}

fn rect_xy(x0: i32, y0: i32, x1: i32, y1: i32) -> Vec<[i32; 2]> {
    vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]
}

fn bnd(layer: i16, datatype: i16, xy: Vec<[i32; 2]>) -> GdsBoundary {
    GdsBoundary { layer, datatype, xy }
}

fn txt(layer: i16, texttype: i16, xy: [i32; 2], s: &str) -> GdsText {
    GdsText { layer, texttype, string: s.into(), xy, strans: 0, mag: 1.0, angle_deg: 0.0 }
}

fn sref(sname: &str, xy: [i32; 2]) -> GdsSref {
    GdsSref { sname: sname.into(), strans: 0, mag: 1.0, angle_deg: 0.0, xy }
}

/// SOI layout (1 nm DBU): `WG` cell with a 40 x 0.5 um strip and a 10 x 6 um pad with a 4 x 2 um keyhole hole
/// on (1, 0); `VIA` cell with a 1 x 1 um square on (2, 0) arrayed 2 x 1 onto the pad; a pad-sized metal (3, 0)
/// and pins on (10, 0).
fn soi_library(hierarchical: bool) -> GdsLibrary {
    let wg_strip = rect_xy(-20_000, -250, 20_000, 250);
    let pad_keyhole = vec![
        [15_000, 8_000],
        [5_000, 8_000],
        [5_000, 4_000],
        [8_000, 4_000],
        [8_000, 6_000],
        [12_000, 6_000],
        [12_000, 4_000],
        [8_000, 4_000],
        [5_000, 4_000],
        [5_000, 2_000],
        [15_000, 2_000],
        [15_000, 8_000],
    ];
    let via_sq = rect_xy(-500, -500, 500, 500);
    let metal = rect_xy(5_000, 2_000, 15_000, 8_000);
    let pins =
        vec![txt(10, 0, [0, 0], "WG_CORE"), txt(10, 0, [10_000, 3_000], "PAD1"), txt(10, 0, [6_500, 3_000], "V1")];
    if hierarchical {
        let wg = GdsCell {
            name: "WG".into(),
            boundaries: vec![bnd(1, 0, wg_strip), bnd(1, 0, pad_keyhole)],
            ..Default::default()
        };
        let via = GdsCell { name: "VIA".into(), boundaries: vec![bnd(2, 0, via_sq)], ..Default::default() };
        let top = GdsCell {
            name: "CHIP".into(),
            boundaries: vec![bnd(3, 0, metal)],
            srefs: vec![sref("WG", [0, 0])],
            arefs: vec![GdsAref {
                sname: "VIA".into(),
                strans: 0,
                mag: 1.0,
                angle_deg: 0.0,
                cols: 2,
                rows: 1,
                xy: [[6_500, 3_000], [20_500, 3_000], [6_500, 4_000]],
            }],
            texts: pins,
            ..Default::default()
        };
        GdsLibrary { version: 600, name: "SOI".into(), user_unit: 1e-3, dbu_m: 1e-9, cells: vec![wg, via, top] }
    } else {
        let top = GdsCell {
            name: "CHIP".into(),
            boundaries: vec![
                bnd(1, 0, wg_strip),
                bnd(1, 0, pad_keyhole),
                bnd(2, 0, rect_xy(6_000, 2_500, 7_000, 3_500)),
                bnd(2, 0, rect_xy(13_000, 2_500, 14_000, 3_500)),
                bnd(3, 0, metal),
            ],
            texts: pins,
            ..Default::default()
        };
        GdsLibrary { version: 600, name: "SOI_FLAT".into(), user_unit: 1e-3, dbu_m: 1e-9, cells: vec![top] }
    }
}

fn soi_stack_opts(metal_thickness: f64) -> GdsStackImportOptions {
    GdsStackImportOptions {
        base: GdsImportOptions { pin_layer: Some((10, 0)), ..Default::default() },
        layers: vec![
            GdsStackLayer { gds_layer: (1, 0), name: "si".into(), z0: 0.0, z1: 0.22 * UM, kind: GdsLayerKind::Solid },
            GdsStackLayer {
                gds_layer: (2, 0),
                name: "via".into(),
                z0: 0.22 * UM,
                z1: 1.0 * UM,
                kind: GdsLayerKind::Solid,
            },
            GdsStackLayer {
                gds_layer: (3, 0),
                name: "metal".into(),
                z0: 1.0 * UM,
                z1: 1.0 * UM + metal_thickness,
                kind: GdsLayerKind::Sheet { thickness: metal_thickness, etch_depth: 0.0 },
            },
        ],
        cladding: Some(((-25.0 * UM, -5.0 * UM, -2.0 * UM), (25.0 * UM, 12.0 * UM, 3.0 * UM), "SiO2".into())),
    }
}

#[test]
fn hierarchical_soi_stack_imports_to_exact_extruded_3d_solids_with_sheets_and_pins() {
    let lib = soi_library(true);
    let bytes = write_gds(&lib).unwrap();
    let res = import_gds_stack_bytes(&bytes, &soi_stack_opts(0.0)).unwrap();

    assert_eq!(res.stats.cell, "CHIP");
    assert_eq!(res.regions, vec!["SiO2", "PAD1", "WG_CORE", "V1", "via_1"]);
    assert_eq!(res.sheet_features, vec!["PAD1_1"]);
    assert_eq!(res.stats.n_solids, 4);
    assert_eq!(res.stats.n_sheets, 1);
    assert_eq!(res.stats.n_hole_rings, 1, "the keyhole pad must import with exactly one hole");
    // `V1` sits on the via *and* on the pad below it: the first matching layer in stack order (si) claims the
    // pin label, while the via island is still named after it.
    assert_eq!(
        res.pins,
        vec![
            ("PAD1".to_string(), "PAD1".to_string()),
            ("V1".to_string(), "PAD1".to_string()),
            ("WG_CORE".to_string(), "WG_CORE".to_string())
        ]
    );

    let ev = res.model.eval(Tier::Complex).unwrap();
    let cx = ev.complex();
    cx.check_topo().unwrap();
    cx.check_geom().unwrap();
    assert!(ev.layer_stack().is_some(), "GDS stack must take the prismatic LayerStack fast path");
    assert!(ev.faces().iter().any(|f| f.is_sheet()), "metal Op::Sheet must produce sheet faces");

    let vol = |name: &str| ev.regions().iter().find(|r| r.name == name).unwrap_or_else(|| panic!("{name}")).measure;
    let h_si = 0.22 * UM;
    let h_via = 0.78 * UM;
    let want_pad = (60.0 - 8.0) * UM * UM * h_si;
    let want_wg = 40.0 * 0.5 * UM * UM * h_si;
    let want_via = 1.0 * UM * UM * h_via;
    let want_box = 50.0 * UM * 17.0 * UM * 5.0 * UM;
    for (name, want) in [("PAD1", want_pad), ("WG_CORE", want_wg), ("V1", want_via), ("via_1", want_via)] {
        assert!(rel_close(vol(name), want, 1e-9), "{name}: {:e} vs {want:e}", vol(name));
        let nominal = res.stats.solid_volumes.iter().find(|(n, _)| n == name).unwrap().1;
        assert!(rel_close(nominal, want, 1e-12), "{name} nominal {nominal:e} vs {want:e}");
    }
    let want_clad = want_box - want_pad - want_wg - 2.0 * want_via;
    assert!(rel_close(vol("SiO2"), want_clad, 1e-9), "SiO2: {:e} vs {want_clad:e}", vol("SiO2"));
    let total: f64 = ev.regions().iter().map(|r| r.measure).sum();
    assert!(rel_close(total, want_box, 1e-9));

    // Flat vs hierarchical (SREF + AREF) layouts yield the same regions and volumes; repeated imports are bit-identical.
    let flat = import_gds_stack_library(&soi_library(false), &soi_stack_opts(0.0)).unwrap();
    assert_eq!(flat.regions, res.regions);
    let ev_flat = flat.model.eval(Tier::Complex).unwrap();
    for (a, b) in ev.regions().iter().zip(ev_flat.regions()) {
        assert_eq!(a.name, b.name);
        assert!(rel_close(a.measure, b.measure, 1e-9));
    }
    let again = import_gds_stack_bytes(&bytes, &soi_stack_opts(0.0)).unwrap();
    assert_eq!(again.model.list, res.model.list);
    assert_eq!(again.sheets, res.sheets);

    // Finite-thickness metal: the conductor cavity [1.0, 1.1] um over the 60 um^2 pad leaves the overlay.
    let t_m = 0.1 * UM;
    let thick = import_gds_stack_bytes(&bytes, &soi_stack_opts(t_m)).unwrap();
    let ev_t = thick.model.eval(Tier::Complex).unwrap();
    ev_t.complex().check_topo().unwrap();
    ev_t.complex().check_geom().unwrap();
    let total_t: f64 = ev_t.regions().iter().map(|r| r.measure).sum();
    assert!(rel_close(total_t, want_box - 60.0 * UM * UM * t_m, 1e-9), "thick total {total_t:e}");

    // 3D layer-stack export: one structure per z-slab plus an SREF-ing top cell, re-importable per (region, slab).
    let exp = export_complex_to_gds(&ev, "SOI3D", 1e-9).unwrap();
    let st = ev.layer_stack().unwrap();
    assert_eq!(exp.cells.len(), st.layers.len() + 1);
    let exp_bytes = write_gds(&exp).unwrap();
    assert_eq!(parse_gds(&exp_bytes).unwrap(), exp);
    let k_si = st.layers.iter().position(|l| l.z0.abs() < 1e-18 && (l.z1 - h_si).abs() < 1e-18).unwrap();
    let r_wg = ev.regions().iter().position(|r| r.name == "WG_CORE").unwrap();
    let slab = import_gds_bytes(
        &exp_bytes,
        &GdsImportOptions {
            layers: vec![("wg".into(), (r_wg as i16 + 1, k_si as i16))],
            pin_layer: Some((GDS_EXPORT_LABEL_LAYER, k_si as i16)),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(slab.cell, "SOI3D");
    assert_eq!(slab.sheets.len(), 1);
    assert_eq!(slab.sheets[0].name, "WG_CORE");
    assert!(rel_close(slab.sheets[0].area, 20.0 * UM * UM, 1e-12));
}

#[test]
fn stack_import_rejects_bad_configs() {
    let bytes = write_gds(&soi_library(true)).unwrap();
    let mut bad = soi_stack_opts(0.0);
    bad.layers[0].z1 = bad.layers[0].z0;
    assert!(import_gds_stack_bytes(&bytes, &bad).unwrap_err().0.contains("z1 > z0"));
    let mut dup = soi_stack_opts(0.0);
    dup.layers[1].name = "si".into();
    assert!(import_gds_stack_bytes(&bytes, &dup).unwrap_err().0.contains("twice"));
    let mut clash = soi_stack_opts(0.0);
    clash.cladding.as_mut().unwrap().2 = "PAD1".into();
    assert!(import_gds_stack_bytes(&bytes, &clash).unwrap_err().0.contains("collides"));
    let mut sheets_only = soi_stack_opts(0.0);
    sheets_only.cladding = None;
    sheets_only.layers.retain(|l| matches!(l.kind, GdsLayerKind::Sheet { .. }));
    assert!(import_gds_stack_bytes(&bytes, &sheets_only).unwrap_err().0.contains("no solid regions"));
}

/// Library exercising every element kind: boundaries (one unclosed), all path types, a reflected / magnified /
/// rotated `SREF`, a 3 x 2 `AREF`, and a `TEXT` pin.
fn roundtrip_library() -> GdsLibrary {
    let unit = GdsCell {
        name: "UNIT".into(),
        boundaries: vec![bnd(1, 0, rect_xy(0, 0, 2_000, 1_000))],
        paths: vec![GdsPath {
            layer: 2,
            datatype: 0,
            pathtype: 2,
            width: 200,
            bgnextn: 0,
            endextn: 0,
            xy: vec![[0, 1_500], [2_000, 1_500]],
        }],
        ..Default::default()
    };
    let top = GdsCell {
        name: "TOP".into(),
        boundaries: vec![bnd(
            1,
            0,
            vec![[-20_000, 0], [-10_000, 0], [-10_000, 2_000], [-16_000, 2_000], [-16_000, 6_000], [-20_000, 6_000]],
        )],
        paths: vec![GdsPath {
            layer: 3,
            datatype: 0,
            pathtype: 4,
            width: 500,
            bgnextn: 100,
            endextn: 300,
            xy: vec![[0, 20_000], [5_000, 20_000]],
        }],
        srefs: vec![GdsSref {
            sname: "UNIT".into(),
            strans: STRANS_REFLECT_X,
            mag: 2.0,
            angle_deg: 90.0,
            xy: [10_000, 0],
        }],
        arefs: vec![GdsAref {
            sname: "UNIT".into(),
            strans: 0,
            mag: 1.0,
            angle_deg: 0.0,
            cols: 3,
            rows: 2,
            xy: [[0, -10_000], [9_000, -10_000], [0, -6_000]],
        }],
        texts: vec![txt(10, 0, [-18_000, 3_000], "PIN_A")],
    };
    GdsLibrary { version: 600, name: "RT".into(), user_unit: 1e-3, dbu_m: 1e-9, cells: vec![unit, top] }
}

#[test]
fn write_gds_parse_gds_import_roundtrip_is_exact() {
    let lib = roundtrip_library();
    let bytes = write_gds(&lib).unwrap();
    let parsed = parse_gds(&bytes).unwrap();

    // Only difference: the unclosed L-shape boundary comes back closed.
    let mut want = lib.clone();
    let l_shape = &mut want.cells[1].boundaries[0].xy;
    l_shape.push(l_shape[0]);
    assert_eq!(parsed, want);
    assert_eq!(parsed.dbu_m.to_bits(), 1e-9f64.to_bits());
    assert_eq!(parsed.user_unit.to_bits(), 1e-3f64.to_bits());
    // Byte-deterministic re-encoding.
    assert_eq!(write_gds(&parsed).unwrap(), bytes);

    let opts = GdsImportOptions {
        layers: vec![("m1".into(), (1, 0)), ("m2".into(), (2, 0)), ("m3".into(), (3, 0))],
        pin_layer: Some((10, 0)),
        ..Default::default()
    };
    let from_bytes = import_gds_bytes(&bytes, &opts).unwrap();
    let from_lib = import_gds_library(&lib, &opts).unwrap();
    assert_eq!(from_bytes, from_lib, "binary round trip must import bit-identically");
    assert_eq!(from_bytes.cell, "TOP");
    assert_eq!(from_bytes.pins, vec![("PIN_A".to_string(), "PIN_A".to_string())]);

    let area_of = |key: &str| -> f64 { from_bytes.sheets.iter().filter(|s| s.layer_key == key).map(|s| s.area).sum() };
    let n_of = |key: &str| from_bytes.sheets.iter().filter(|s| s.layer_key == key).count();
    // m1: L-shape 3.6e-11 + SREF (mag 2) 8e-12 + 6 AREF rects of 2e-12.
    assert_eq!(n_of("m1"), 8);
    assert!(rel_close(area_of("m1"), 3.6e-11 + 8e-12 + 6.0 * 2e-12, 1e-12), "m1 {:e}", area_of("m1"));
    let q1 = from_bytes.sheets.iter().find(|s| s.name == "PIN_A").unwrap();
    assert!(rel_close(q1.area, 3.6e-11, 1e-12));
    let sref_sheet = from_bytes
        .sheets
        .iter()
        .find(|s| s.layer_key == "m1" && (s.bbox[0] - 10e-6).abs() < 1e-15)
        .expect("reflected/magnified/rotated SREF instance");
    assert!(rel_close(sref_sheet.area, 8e-12, 1e-12));
    for (got, want) in sref_sheet.bbox.iter().zip([10e-6, 0.0, 12e-6, 4e-6]) {
        assert!((got - want).abs() < 1e-18, "SREF bbox {got:e} vs {want:e}");
    }
    // m2: magnified SREF path (400 x 4400 DBU) + 6 AREF paths (2200 x 200 DBU).
    assert_eq!(n_of("m2"), 7);
    assert!(rel_close(area_of("m2"), 1.76e-12 + 6.0 * 0.44e-12, 1e-12), "m2 {:e}", area_of("m2"));
    // m3: pathtype-4 path with explicit extensions: (5000 + 100 + 300) x 500 DBU.
    assert_eq!(n_of("m3"), 1);
    assert!(rel_close(area_of("m3"), 2.7e-12, 1e-12));
    for (got, want) in from_bytes
        .sheets
        .iter()
        .find(|s| s.layer_key == "m3")
        .unwrap()
        .bbox
        .iter()
        .zip([-0.1e-6, 19.75e-6, 5.3e-6, 20.25e-6])
    {
        assert!((got - want).abs() < 1e-18, "m3 bbox {got:e} vs {want:e}");
    }
}

#[test]
fn region_export_roundtrips_names_holes_and_areas() {
    let mut m = Model::new_2d();
    let a = m.rect("a", (0.0, 0.0), (10.0 * UM, 5.0 * UM));
    let outer = m.rect("outer", (20.0 * UM, 0.0), (40.0 * UM, 20.0 * UM));
    let h1 = m.rect("h1", (25.0 * UM, 5.0 * UM), (30.0 * UM, 10.0 * UM));
    let h2 = m.rect("h2", (32.0 * UM, 12.0 * UM), (36.0 * UM, 18.0 * UM));
    let b = m.difference("b", outer, &[h1, h2]);
    let c = m.circle("c", (-20.0 * UM, 0.0), 5.0 * UM);
    m.overlay(&[("A", a), ("B", b), ("C", c)]);
    let ev = m.eval(Tier::Complex).unwrap();

    let lib = export_complex_to_gds(&ev, "EXP2D", 1e-9).unwrap();
    assert_eq!(lib.cells.len(), 1);
    let bytes = write_gds(&lib).unwrap();
    assert_eq!(bytes, export_model_to_gds_bytes(&m, "EXP2D", 1e-9).unwrap(), "export must be deterministic");
    assert_eq!(parse_gds(&bytes).unwrap(), lib);

    let res = import_gds_bytes(
        &bytes,
        &GdsImportOptions {
            layers: vec![("la".into(), (1, 0)), ("lb".into(), (2, 0)), ("lc".into(), (3, 0))],
            pin_layer: Some((GDS_EXPORT_LABEL_LAYER, 0)),
            ..Default::default()
        },
    )
    .unwrap();
    let names: Vec<&str> = res.sheets.iter().map(|s| s.name.as_str()).collect();
    assert_eq!(names, vec!["A", "B", "C"]);
    let sa = &res.sheets[0];
    let sb = &res.sheets[1];
    let sc = &res.sheets[2];
    assert!(rel_close(sa.area, 50.0 * UM * UM, 1e-12), "A {:e}", sa.area);
    assert_eq!(sb.holes.len(), 2, "keyhole cutlines must decompose back into 2 holes");
    assert!(rel_close(sb.area, (400.0 - 25.0 - 24.0) * UM * UM, 1e-12), "B {:e}", sb.area);
    for (s, r) in [(sa, 0usize), (sb, 1)] {
        assert!(
            rel_close(s.area, ev.regions()[r].measure, 1e-12),
            "{}: {:e} vs {:e}",
            s.name,
            s.area,
            ev.regions()[r].measure
        );
    }
    // The circle is discretised with sagitta <= dbu / 4 (plus DBU rounding).
    let exact_c = std::f64::consts::PI * 25.0 * UM * UM;
    assert!(rel_close(sc.area, exact_c, 1e-4), "C {:e} vs {exact_c:e}", sc.area);
    assert!(sc.area < exact_c);
}

#[test]
fn writer_and_exporter_reject_overflow_and_malformed_input() {
    // Record-length bound: one BOUNDARY may carry at most GDS_MAX_XY_POINTS points.
    let n = GDS_MAX_XY_POINTS + 10;
    let big: Vec<[i32; 2]> = (0..n)
        .map(|i| {
            let t = std::f64::consts::TAU * i as f64 / n as f64;
            [(1e6 * t.cos()).round() as i32, (1e6 * t.sin()).round() as i32]
        })
        .collect();
    let mut lib = GdsLibrary {
        version: 600,
        name: "BAD".into(),
        user_unit: 1e-3,
        dbu_m: 1e-9,
        cells: vec![GdsCell { name: "TOP".into(), boundaries: vec![bnd(1, 0, big)], ..Default::default() }],
    };
    assert!(write_gds(&lib).unwrap_err().0.contains("8191"));
    lib.cells[0].boundaries = vec![bnd(1, 0, vec![[0, 0], [1, 1], [0, 0]])];
    assert!(write_gds(&lib).unwrap_err().0.contains("3 distinct"));
    lib.cells[0].boundaries.clear();
    lib.cells[0].srefs = vec![sref("MISSING", [0, 0])];
    assert!(write_gds(&lib).unwrap_err().0.contains("unknown cell"));
    lib.cells[0].srefs = vec![GdsSref { sname: "TOP".into(), strans: 0, mag: f64::NAN, angle_deg: 0.0, xy: [0, 0] }];
    assert!(write_gds(&lib).unwrap_err().0.contains("magnification"));
    lib.cells[0].srefs.clear();
    lib.cells.push(GdsCell { name: "TOP".into(), ..Default::default() });
    assert!(write_gds(&lib).unwrap_err().0.contains("duplicate"));
    lib.cells.pop();
    lib.dbu_m = 0.0;
    assert!(write_gds(&lib).unwrap_err().0.contains("dbu_m"));

    // i32 DBU overflow: 10 um geometry at a 1e-18 m database unit needs 1e13 DBU.
    let mut m = Model::new_2d();
    let r = m.rect("r", (0.0, 0.0), (10.0 * UM, 10.0 * UM));
    m.overlay(&[("R", r)]);
    let ev = m.eval(Tier::Complex).unwrap();
    assert!(export_complex_to_gds(&ev, "OVF", 1e-18).unwrap_err().0.contains("i32"));
    assert!(export_complex_to_gds(&ev, "", 1e-9).is_err());
    let ev_b = m.eval(Tier::Classify).unwrap();
    assert!(export_complex_to_gds(&ev_b, "LOW", 1e-9).unwrap_err().0.contains("Tier::Complex"));
}

#[test]
fn thousand_pins_on_thousand_polygons_match_fast_and_bit_exactly() {
    // 40 x 25 AREF of 4 x 4 um pads at 10 um pitch, plus one TEXT pin per pad center (labels in shuffled order).
    let (cols, rows) = (40i32, 25i32);
    let pad =
        GdsCell { name: "PAD".into(), boundaries: vec![bnd(1, 0, rect_xy(0, 0, 4_000, 4_000))], ..Default::default() };
    let mut texts = Vec::with_capacity((cols * rows) as usize);
    for k in 0..cols * rows {
        let j = (k * 7919) % (cols * rows); // deterministic permutation of the emission order
        let (ic, ir) = (j % cols, j / cols);
        texts.push(txt(10, 0, [ic * 10_000 + 2_000, ir * 10_000 + 2_000], &format!("P{j:04}")));
    }
    let top = GdsCell {
        name: "TOP".into(),
        arefs: vec![GdsAref {
            sname: "PAD".into(),
            strans: 0,
            mag: 1.0,
            angle_deg: 0.0,
            cols: cols as i16,
            rows: rows as i16,
            xy: [[0, 0], [cols * 10_000, 0], [0, rows * 10_000]],
        }],
        texts,
        ..Default::default()
    };
    let lib = GdsLibrary { version: 600, name: "PINS".into(), user_unit: 1e-3, dbu_m: 1e-9, cells: vec![pad, top] };
    let bytes = write_gds(&lib).unwrap();

    for simplify_tol in [0.0, 1e-9] {
        let opts = GdsImportOptions {
            layers: vec![("m1".into(), (1, 0))],
            pin_layer: Some((10, 0)),
            simplify_tol,
            ..Default::default()
        };
        let t0 = Instant::now();
        let r1 = import_gds_bytes(&bytes, &opts).unwrap();
        let dt = t0.elapsed();
        let r2 = import_gds_bytes(&bytes, &opts).unwrap();
        eprintln!("1000-pin import (simplify_tol = {simplify_tol:e}): {dt:?}");
        assert!(dt.as_secs_f64() < 60.0, "1000-pin import took {dt:?}");

        assert_eq!(r1, r2, "repeated imports must be bit-identical");
        assert_eq!(r1.sheets.len(), 1000);
        assert_eq!(r1.pins.len(), 1000);
        for (label, sheet) in &r1.pins {
            assert_eq!(label, sheet, "each pin must name exactly its own pad");
        }
        for s in &r1.sheets {
            assert!(rel_close(s.area, 16.0 * UM * UM, 1e-12));
            let j: i32 = s.name[1..].parse().unwrap();
            let (ic, ir) = (j % cols, j / cols);
            assert!(
                (s.centroid[0] - (ic as f64 * 10.0 + 2.0) * UM).abs() < 1e-15,
                "{} centroid {:?}",
                s.name,
                s.centroid
            );
            assert!(
                (s.centroid[1] - (ir as f64 * 10.0 + 2.0) * UM).abs() < 1e-15,
                "{} centroid {:?}",
                s.name,
                s.centroid
            );
        }
    }
}
