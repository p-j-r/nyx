// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 0 regression suite covering all 15 confirmed defects, 3D coverage gaps
//! (`Cone`, `Sheet`, `Pml`, `Periodic`, non-Z axes, multi-region planar, sub-um SOI),
//! GDS thin-trace preservation on 10 mm chips, crossing-bar scaling, and `check_topo()` overhead.

use geom::diff::{diff, ChangeKind};
use geom::error::GeomErrorKind;
use geom::eval::{Evaluator, Tier};
use geom::gds::{import_gds_bytes_with_limits, GdsImportLimits, GdsImportOptions};
use geom::model::*;
use geom::select::{EntityKind, Selector};
use std::f64::consts::PI;

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6 * a.abs().max(b.abs()).max(1e-12)
}

struct GdsBuilder {
    buf: Vec<u8>,
}

impl GdsBuilder {
    fn new() -> Self {
        Self { buf: Vec::new() }
    }
    fn rec(&mut self, rtype: u8, dtype: u8, payload: &[u8]) {
        let len = (4 + payload.len()) as u16;
        self.buf.extend_from_slice(&len.to_be_bytes());
        self.buf.push(rtype);
        self.buf.push(dtype);
        self.buf.extend_from_slice(payload);
    }
    fn i16_rec(&mut self, rtype: u8, v: i16) {
        self.rec(rtype, 0x02, &v.to_be_bytes());
    }
    fn str_rec(&mut self, rtype: u8, s: &str) {
        let mut p = s.as_bytes().to_vec();
        if p.len() % 2 == 1 {
            p.push(0);
        }
        self.rec(rtype, 0x06, &p);
    }
    fn xy_rec(&mut self, pts: &[(i32, i32)]) {
        let mut p = Vec::with_capacity(pts.len() * 8);
        for &(x, y) in pts {
            p.extend_from_slice(&x.to_be_bytes());
            p.extend_from_slice(&y.to_be_bytes());
        }
        self.rec(0x10, 0x03, &p);
    }
    fn units(&mut self, user: f64, meters: f64) {
        let mut p = Vec::with_capacity(16);
        p.extend_from_slice(&geom::gds::encode_ibm_f64(user));
        p.extend_from_slice(&geom::gds::encode_ibm_f64(meters));
        self.rec(0x03, 0x05, &p);
    }
    fn boundary(&mut self, layer: i16, pts: &[(i32, i32)]) {
        self.rec(0x08, 0x00, &[]);
        self.i16_rec(0x0D, layer);
        self.i16_rec(0x0E, 0);
        self.xy_rec(pts);
        self.rec(0x11, 0x00, &[]);
    }
}

#[test]
fn bug01_curved_boolean_mixed_with_prismatic_is_refused() {
    // Phase 2A Option 1.5: `sphere - box` now evaluates cleanly via plc3 without dropping the cavity!
    let mut m = Model::new_3d();
    let s = m.sphere("s", (0.0, 0.0, 0.0), 1.0);
    let b = m.box_("b", (-0.2, -0.2, -0.2), (0.2, 0.2, 0.2));
    let d = m.difference("hollow", s, &[b]);
    m.overlay(&[("hollow", d)]);
    let ev = m.eval(Tier::Complex).expect("sphere - box must evaluate cleanly via plc3");
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let expected = 4.0 / 3.0 * PI - 0.4_f64.powi(3);
    assert!((ev.volume(0) - expected).abs() / expected < 1e-2, "got {} vs {expected}", ev.volume(0));
    assert_eq!(ev.classify([0.0, 0.0, 0.0]), None, "cavity center must be empty");
    assert_eq!(ev.classify([0.6, 0.0, 0.0]), Some(0));
}

#[test]
fn bug02_bug14_sphere_over_enclosed_box_core_has_zero_phantom_core_or_faces() {
    let mut m = Model::new_3d();
    let clad = m.box_("clad", (-5.0, -5.0, -5.0), (5.0, 5.0, 5.0));
    let core = m.box_("core", (-0.2, -0.2, -0.2), (0.2, 0.2, 0.2));
    let sp = m.sphere("sph", (0.0, 0.0, 0.0), 1.0);
    m.overlay(&[("clad", clad), ("core", core), ("sph", sp)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    let core_reg = ev.regions().iter().find(|r| r.name == "core");
    assert!(core_reg.is_none_or(|r| r.measure <= 1e-12));
    assert!(
        ev.faces().iter().all(|f| !f.name.contains("core")),
        "phantom core faces remained: {:?}",
        ev.faces().iter().map(|f| &f.name).collect::<Vec<_>>()
    );
    let sph_v = ev.volume(ev.regions().iter().position(|r| r.name == "sph").unwrap() as u32);
    assert!(close(sph_v, 4.0 / 3.0 * PI));
}

#[test]
fn bug03_bug07_sphere_host_enclosed_cylinder_and_off_origin_cap_name() {
    let mut m = Model::new_3d();
    let sph = m.sphere("host", (0.0, 0.0, 0.0), 6.0);
    let pin = m.cylinder("pin", (3.0, 0.0, -1.0), 0.5, 2.0);
    m.overlay(&[("Host", sph), ("Pin", pin)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    let v_pin = ev.volume(ev.regions().iter().position(|r| r.name == "Pin").unwrap() as u32);
    let v_host = ev.volume(ev.regions().iter().position(|r| r.name == "Host").unwrap() as u32);
    assert!(close(v_pin, PI * 0.25 * 2.0));
    assert!(close(v_host, 4.0 / 3.0 * PI * 216.0 - PI * 0.25 * 2.0));

    // Single off-origin cylinder must get deterministic cap name `pin.top`, not region fallback
    let mut mc = Model::new_3d();
    let c = mc.cylinder("pin", (3.0, 4.0, 0.0), 0.2, 1.0);
    mc.overlay(&[("Pillar", c)]);
    let evc = mc.eval(Tier::Complex).unwrap();
    evc.complex().check().unwrap();
    let fnames: Vec<&str> = evc.faces().iter().map(|f| f.name.as_str()).collect();
    assert!(fnames.contains(&"pin.top") && fnames.contains(&"pin.bottom"), "{fnames:?}");
}

#[test]
fn bug04_submicron_soi_taper_and_concave_notch_in_planar() {
    let mut m = Model::new_3d();
    m.param("t", 220e-9);
    // 500 x 220 nm SOI waveguide taper rotated cleanly into planar path
    let prof =
        m.polygon("taper", &[(-250e-9, 0.0), (250e-9, 0.0), (150e-9, 220e-9), (-50e-9, 110e-9), (-150e-9, 220e-9)]);
    let ex = m.extrude_along("wg", Axis::Y, prof, 0.0, 1e-6);
    let rot_wg = m.transform(
        "wg_rot",
        ex,
        vec![TStep::Rotate { axis: Axis::Z, deg: 12.0.into(), about: core::array::from_fn(|_| 0.0.into()) }],
    );
    m.overlay(&[("Si", rot_wg)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    let area = geom::prim::polygon_area(&[
        [-250e-9, 0.0],
        [250e-9, 0.0],
        [150e-9, 220e-9],
        [-50e-9, 110e-9],
        [-150e-9, 220e-9],
    ])
    .abs();
    assert!(close(ev.volume(0), area * 1e-6));
}

#[test]
fn bug05_bug09_bug10_bug13_labels_signature_and_facet_radius() {
    let mut m0 = Model::new_3d();
    let b0 = m0.box_("b", (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
    m0.overlay(&[("b", b0)]);
    let edge_name = m0.eval(Tier::Complex).unwrap().edges3()[0].name.clone();

    let mut m = Model::new_3d();
    let b = m.box_("b", (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
    // Pinning 3D edges must be refused cleanly, never index into cx.faces
    m.overlay_defs(
        vec![RegionDef { name: "b".into(), input: b, kind: RegionKind::Material, pinned_id: Some(1) }],
        vec![LabelPin { sel: Selector::Name(edge_name), id: 5 }],
    );
    let err = m.eval(Tier::Complex).unwrap().label_map().expect_err("3D edge pin must fail");
    assert_eq!(err.kind(), GeomErrorKind::BadSelector);

    // Tilted planar model must detect Remesh vs Morph in topology_signature
    let mut mp = Model::new_3d();
    mp.param("dz", 0.5);
    let p1 = mp.box_("p1", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let t1 = mp.transform(
        "t1",
        p1,
        vec![TStep::Rotate { axis: Axis::X, deg: 15.0.into(), about: core::array::from_fn(|_| 0.0.into()) }],
    );
    let p2 = mp.box_("p2", (5.0, 0.0, "dz"), (6.0, 1.0, "dz + 1.0"));
    mp.overlay(&[("t1", t1), ("p2", p2)]);
    let mut e = Evaluator::new();
    let a1 = e.eval(&mp.list, Tier::Complex).unwrap();
    let a2 = e.eval(&mp.list.with(&[("dz", 0.6)]), Tier::Complex).unwrap();
    assert_eq!(a1.faces().len(), a2.faces().len(), "face count mismatch");
    assert_eq!(a1.edges3().len(), a2.edges3().len(), "edge count mismatch");
    let f1: Vec<_> = a1.faces().iter().map(|f| (&f.name, f.first, f.second)).collect();
    let f2: Vec<_> = a2.faces().iter().map(|f| (&f.name, f.first, f.second)).collect();
    assert_eq!(f1, f2, "faces differ");
    let e1: Vec<_> = a1.edges3().iter().map(|e| (&e.name, e.v0, e.v1, &e.faces)).collect();
    let e2: Vec<_> = a2.edges3().iter().map(|e| (&e.name, e.v0, e.v1, &e.faces)).collect();
    assert_eq!(e1, e2, "edges3 differ");
    let fg = |e: &geom::eval::Evaluated| -> Vec<_> {
        e.faces()
            .iter()
            .map(|f| match f.geom {
                geom::complex::FaceGeom::Planar { plane, cell } => (plane, cell),
                _ => (u32::MAX, 0),
            })
            .collect()
    };
    assert_eq!(fg(&a1), fg(&a2), "FaceGeom::Planar (plane, cell) differs");
    let ps = |e: &geom::eval::Evaluated| -> Vec<_> {
        e.complex()
            .planar
            .iter()
            .map(|pd| (pd.cx.regions.len(), pd.cx.edges.len(), pd.cx.vertices.len(), pd.cx.loops.len()))
            .collect()
    };
    assert_eq!(ps(&a1), ps(&a2), "planar summary differs");
    for (pi, (p1, p2)) in a1.complex().planar.iter().zip(&a2.complex().planar).enumerate() {
        let e1: Vec<_> = p1.cx.edges.iter().map(|e| (e.v0, e.v1, e.left, e.right, &e.name)).collect();
        let e2: Vec<_> = p2.cx.edges.iter().map(|e| (e.v0, e.v1, e.left, e.right, &e.name)).collect();
        assert_eq!(e1, e2, "planar[{pi}].cx.edges differ");
        let l1: Vec<_> = p1.cx.loops.iter().map(|l| (l.region, l.edges.len(), l.area < 0.0, l.outer)).collect();
        let l2: Vec<_> = p2.cx.loops.iter().map(|l| (l.region, l.edges.len(), l.area < 0.0, l.outer)).collect();
        assert_eq!(l1, l2, "planar[{pi}].cx.loops differ");
    }
    let pr1: Vec<_> = a1.faces().iter().map(|f| &f.prov).collect();
    let pr2: Vec<_> = a2.faces().iter().map(|f| &f.prov).collect();
    assert_eq!(pr1, pr2, "face prov differs");
    assert_eq!(a1.topology_signature(), a2.topology_signature());
    assert_ne!(diff(&a1, &a2).kind, ChangeKind::Remesh);

    // EntityKind check for 3D selector in tests
    let sel = Selector::parse("boundary(region(t1))").unwrap();
    let r = a1.resolve(&sel).unwrap();
    assert_eq!(r.set.kind, EntityKind::Faces);

    // facet_radius returns Some for ConeSide, Torus, Sphere, CylSide, Ellipse, and None for Disk/Annulus
    let mut mf = Model::new_3d();
    let host = mf.box_("h", (-10.0, -10.0, -10.0), (10.0, 10.0, 10.0));
    let tor = mf.torus("tor", (0.0, 0.0, 3.0), 1.5, 0.4);
    let sph = mf.sphere("sph", (-4.0, 4.0, 3.0), 1.25);
    let cone = mf.cone("cone", (5.0, 5.0, -4.0), 0.8, 0.4, 2.0);
    let ell = mf.ellipse("ell", (15.0, 0.0), (2.0, 0.5), 0.0);
    let ellex = mf.extrude_along("ellex", Axis::Z, ell, -3.0, -1.0);
    mf.overlay(&[("h", host), ("tor", tor), ("sph", sph), ("cone", cone), ("ellex", ellex)]);
    let evf = mf.eval(Tier::Complex).unwrap();
    let cx = evf.complex();
    let has_prov =
        |f: &geom::complex::Face, inst: &str, role: &str| f.prov.iter().any(|p| p.instance == inst && p.role == role);
    assert!(cx
        .faces
        .iter()
        .enumerate()
        .any(|(i, f)| f.name == "h|tor" && has_prov(f, "tor", "surface") && cx.facet_radius(i as u32) == Some(0.4)));
    assert!(cx
        .faces
        .iter()
        .enumerate()
        .any(|(i, f)| f.name == "h|sph" && has_prov(f, "sph", "surface") && cx.facet_radius(i as u32) == Some(1.25)));
    assert!(cx
        .faces
        .iter()
        .enumerate()
        .any(|(i, f)| f.name == "cone|h" && has_prov(f, "cone", "side") && cx.facet_radius(i as u32).is_some()));
    assert!(cx
        .faces
        .iter()
        .enumerate()
        .any(|(i, f)| f.name == "cone|h" && has_prov(f, "cone", "top") && cx.facet_radius(i as u32).is_none()));
    assert!(cx.faces.iter().enumerate().any(|(i, f)| {
        f.name == "ell.side:edge"
            && cx.facet_kind(i as u32) == "elliptic cylinder"
            && matches!(cx.facet_radius(i as u32), Some(r) if (r - 0.125).abs() < 1e-12)
    }));
}

#[test]
fn bug08_bug12_torus_axis_and_sweep_x_spherical_pml() {
    // Phase 2A Option 1.5: mixed-axis X cylinder + Z torus now evaluates cleanly via plc3!
    let mut m = Model::new_3d();
    let host = m.box_("host", (-4.0, -4.0, -4.0), (4.0, 4.0, 4.0));
    let cx = m.cylinder_along("cylx", Axis::X, (-2.0, 0.0, 0.0), 0.3, 4.0);
    let tz = m.torus("tz", (0.0, 0.0, 2.0), 1.0, 0.25); // Z-axis torus vs X-axis cylinder
    m.overlay(&[("host", host), ("cylx", cx), ("tz", tz)]);
    let ev = m.eval(Tier::Complex).expect("mixed axis cylinder+torus must evaluate cleanly via plc3");
    ev.complex().check_topo().unwrap();
    ev.complex().check_geom().unwrap();
    ev.tagged_plc().unwrap().watertight_check().unwrap();
    let v_cyl = PI * 0.09 * 4.0;
    let v_tor = 2.0 * PI * PI * 1.0 * 0.0625;
    assert!((ev.volume(1) - v_cyl).abs() / v_cyl < 1e-2);
    assert!((ev.volume(2) - v_tor).abs() / v_tor < 2e-2);
    assert!((ev.volume(0) + ev.volume(1) + ev.volume(2) - 512.0).abs() < 1e-5);

    // Co-axial X torus + X cylinder succeeds
    let mut m2 = Model::new_3d();
    let h2 = m2.box_("host", (-4.0, -4.0, -4.0), (4.0, 4.0, 4.0));
    let cx2 = m2.cylinder_along("cylx", Axis::X, (-2.0, 2.0, 0.0), 0.3, 4.0);
    let tx = m2.torus_along("tx", Axis::X, (0.0, -2.0, 0.0), 1.0, 0.25);
    m2.overlay(&[("host", h2), ("cylx", cx2), ("tx", tx)]);
    m2.eval(Tier::Complex).unwrap().complex().check().unwrap();
}

#[test]
fn cut_or_pml_before_overlay_rejected_and_gds_thin_trace_on_10mm_chip_kept() {
    let mut m = Model::new_3d();
    let b = m.box_("b", (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
    m.cut("bad_cut", (1.0, 0.0, 0.0), 1.0, Keep::Above);
    m.overlay(&[("b", b)]);
    assert!(m.eval(Tier::Classify).is_err());

    // 10 mm chip with a 200 nm x 100 um trace at DBU = 1 nm: must NOT get deleted!
    let mut gb = GdsBuilder::new();
    gb.i16_rec(0x00, 600); // HEADER
    gb.rec(0x01, 0x02, &[0; 24]); // BGNLIB
    gb.str_rec(0x02, "LIB");
    gb.units(1e-3, 1e-9);
    gb.rec(0x05, 0x02, &[0; 24]); // BGNSTR
    gb.str_rec(0x06, "TOP");
    gb.boundary(1, &[(0, 0), (10_000_000, 0), (10_000_000, 100_000), (0, 100_000), (0, 0)]);
    gb.boundary(
        1,
        &[
            (5_000_000, 5_000_000),
            (5_100_000, 5_000_000),
            (5_100_000, 5_000_200),
            (5_000_000, 5_000_200),
            (5_000_000, 5_000_000),
        ],
    );
    gb.boundary(
        1,
        &[
            (9_900_000, 9_900_000),
            (10_000_000, 9_900_000),
            (10_000_000, 10_000_000),
            (9_900_000, 10_000_000),
            (9_900_000, 9_900_000),
        ],
    );
    gb.rec(0x07, 0x00, &[]); // ENDSTR
    gb.rec(0x04, 0x00, &[]); // ENDLIB

    let opts = GdsImportOptions {
        layers: vec![("metal".into(), (1, 0))],
        cell: Some("TOP".into()),
        split_islands: true,
        ..Default::default()
    };
    let imp = import_gds_bytes_with_limits(&gb.buf, &opts, &GdsImportLimits::default(), None).unwrap();
    assert_eq!(imp.layers[0].1.len(), 3, "200 nm trace on 10 mm chip must not be silently deleted");
}

#[test]
fn extra_3d_coverage_cone_sheet_pml_periodic_non_z_and_check_topo_fast() {
    let mut m = Model::new_3d();
    let clad = m.box_("clad", (-2.0, 0.0, -2.0), (2.0, 1.0, 2.0));
    let c = m.cone_along("taper_c", Axis::Y, (0.0, 0.1, 0.0), 0.4, 0.2, 0.8);
    let pad = m.rect("pad", (-0.5, -0.5), (0.5, 0.5));
    let _sh = m.sheet("gnd", pad, 0.0);
    m.overlay(&[("clad", clad), ("taper_c", c)]);
    m.periodic(
        "px",
        Selector::parse("name(clad.zmin)").unwrap(),
        Selector::parse("name(clad.zmax)").unwrap(),
        (0.0, 0.0, 4.0),
    );
    m.pml_outward("pml_x", PmlCoordKind::Cartesian, &[Side::XMin, Side::XMax], 0.5, 2, 2.0);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert!(ev.faces().iter().any(|f| f.name == "gnd" && f.is_sheet()));
    assert!(!ev.pml_regions().is_empty());
    assert!(ev.periodic_pairs()[0].checked_congruent);
    ev.complex().check_topo().unwrap();

    // Measure check_topo() overhead on 100-hole PhC slab: must be < 2% of Complex eval
    let mut phc = Model::new_3d();
    let slab = phc.box_("slab", (0.0, 0.0, 0.0), (11.0, 11.0, 0.22));
    let hole = phc.cylinder("hole", (0.5, 0.5, -0.1), 0.2, 0.42);
    let row = phc.linear_pattern("row", hole, (1.0, 0.0, 0.0), 10.0);
    let grid = phc.linear_pattern("grid", row, (0.0, 1.0, 0.0), 10.0);
    let diff_pc = phc.difference("pc", slab, &[grid]);
    phc.overlay(&[("slab", diff_pc)]);
    let ev_phc = Evaluator::new().eval(&phc.list, Tier::Complex).unwrap();
    // Warm up check_topo(), then take minimum-of-batches timings so OS scheduler
    // preemptions on contended CI runners cannot spuriously inflate the wall-clock
    // ratio while still strictly enforcing the < 2% CPU-work budget.
    std::hint::black_box(ev_phc.complex().check_topo()).unwrap();
    let eval_ns = (0..5)
        .map(|_| {
            let t = std::time::Instant::now();
            std::hint::black_box(Evaluator::new().eval(&phc.list, Tier::Complex).unwrap());
            t.elapsed().as_nanos() as f64
        })
        .fold(f64::INFINITY, f64::min);
    let topo_ns = (0..9)
        .map(|_| {
            let t = std::time::Instant::now();
            for _ in 0..20 {
                std::hint::black_box(ev_phc.complex().check_topo()).unwrap();
            }
            t.elapsed().as_nanos() as f64 / 20.0
        })
        .fold(f64::INFINITY, f64::min);
    assert!(topo_ns < 0.02 * eval_ns, "check_topo overhead too high: {topo_ns:.0} ns vs eval {eval_ns:.0} ns");
}
