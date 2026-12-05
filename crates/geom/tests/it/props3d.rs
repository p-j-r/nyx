// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 1 3D property, fuzz, query, selector, `Complex3`, and `tessellate` invariant tests.

use geom::eval::{Evaluated, Tier};
use geom::expr::Expr;
use geom::model::*;
use geom::query::DiscretizeOpts;
use geom::select::Selector;
use proptest::prelude::*;

#[derive(Clone, Debug)]
enum PrimSpec {
    Box(f64, f64, f64, f64, f64, f64),
    Cyl(f64, f64, f64, f64, f64),
    Ellipse(f64, f64, f64, f64, f64, f64),
    Rounded(f64, f64, f64, f64, f64, f64, f64),
}

fn coord() -> impl Strategy<Value = f64> {
    prop_oneof![(-4i32..4).prop_map(|v| v as f64), -4.0f64..4.0]
}

fn prim_spec() -> impl Strategy<Value = PrimSpec> {
    prop_oneof![
        (coord(), coord(), coord(), 0.5f64..3.0, 0.5f64..3.0, 0.4f64..2.5)
            .prop_map(|(x, y, z, dx, dy, dz)| PrimSpec::Box(x, y, z, dx, dy, dz)),
        (coord(), coord(), coord(), 0.3f64..1.8, 0.4f64..2.5).prop_map(|(x, y, z, r, h)| PrimSpec::Cyl(x, y, z, r, h)),
        (coord(), coord(), 0.4f64..2.0, 0.3f64..1.5, coord(), 0.4f64..2.0)
            .prop_map(|(x, y, rx, ry, z, h)| PrimSpec::Ellipse(x, y, rx, ry, z, h)),
        (coord(), coord(), 0.8f64..2.5, 0.8f64..2.5, 0.1f64..0.35, coord(), 0.4f64..2.0)
            .prop_map(|(x, y, dx, dy, r, z, h)| PrimSpec::Rounded(x, y, dx, dy, r, z, h)),
    ]
}

fn verify_evaluated_3d(ev: &Evaluated) {
    let cx = ev.complex();
    cx.check_topo().expect("check_topo must pass on valid 3D evaluation");
    cx.check_geom().expect("check_geom must pass on valid 3D evaluation");

    let cx3 = ev.complex3().expect("3D Evaluated must populate Complex3");
    assert_eq!(cx3.faces.len(), cx.faces.len());
    assert_eq!(cx3.edges3.len(), cx.edges3.len());
    assert_eq!(cx3.regions.len(), cx.regions.len());

    // Every face should have a surface carrier or finite projection in Complex3.
    for (fi, f) in cx.faces.iter().enumerate() {
        let mid = [
            0.5 * (f.bbox.lo[0] + f.bbox.hi[0]),
            0.5 * (f.bbox.lo[1] + f.bbox.hi[1]),
            0.5 * (f.bbox.lo[2] + f.bbox.hi[2]),
        ];
        if let Some(hit) = cx.facet_surface_hit(fi as u32, mid) {
            assert!(hit.p.iter().all(|v| v.is_finite()));
            assert!(hit.n.iter().all(|v| v.is_finite()));
        }
    }

    // Tessellation must produce finite vertices and in-bounds indices.
    let diag = ev.bounds().diagonal().max(1e-6);
    let dm = ev.tessellate((1e-2 * diag).max(1e-9));
    for p in &dm.points {
        assert!(p.iter().all(|v| v.is_finite()));
    }
    for tri in &dm.tris {
        assert!((tri[0] as usize) < dm.points.len());
        assert!((tri[1] as usize) < dm.points.len());
        assert!((tri[2] as usize) < dm.points.len());
    }

    // Exercise all 11 3D edge queries + guarded 2D edge queries (including OOB index) with zero panics.
    let n_edges = cx.edges3.len();
    for ei in (0..n_edges.min(6)).chain(std::iter::once(n_edges + 7)) {
        let e = ei as u32;
        let opts = DiscretizeOpts { max_dev: 1e-2 * diag, max_len: diag };
        let l3 = ev.edge3_length(e);
        let p0 = ev.edge3_eval(e, 0.25);
        let p1 = ev.edge3_eval(e, 0.75);
        let t0 = ev.edge3_tangent(e, 0.25);
        let k0 = ev.edge3_curvature(e, 0.5);
        let (cq, ct) = ev.edge3_closest(e, p0);
        let rmin = ev.min_radius_of_curvature3(e);
        let cdev = ev.chord_deviation3(e, 0.1, 0.9);
        let fdev = ev.facet_deviation3(e, &[p0, p1]);
        let (mt, mp) = ev.point_at_mid3(e, 0.1, 0.9);
        let pmid = ev.project_midpoint3(e, p0, p1);
        let pts = ev.discretize_edge3(e, opts);
        assert!(l3.is_finite() && k0.is_finite() && ct.is_finite() && mt.is_finite());
        assert!(cdev.is_finite() && fdev.is_finite() && (rmin.is_finite() || rmin.is_infinite()));
        assert!(p0.iter().chain(&t0).chain(&cq).chain(&mp).chain(&pmid).all(|v| v.is_finite()));
        assert!(pts.iter().all(|(u, q)| u.is_finite() && q.iter().all(|v| v.is_finite())));

        // Guarded 2D methods must never panic in 3D.
        let _ = ev.length(e);
        let _ = ev.edge_eval(e, 0.25);
        let _ = ev.edge_tangent(e, 0.25);
        let _ = ev.edge_curvature(e, 0.5);
        let _ = ev.edge_closest(e, p0);
        let _ = ev.min_radius_of_curvature(e);
        let _ = ev.chord_deviation(e, 0.1, 0.9);
        let _ = ev.facet_deviation(e, &[p0, p1]);
        let _ = ev.point_at_mid(e, 0.1, 0.9);
        let _ = ev.project_midpoint(e, p0, p1);
        let _ = ev.discretize_edge(e, opts);
    }

    // Core 3D selectors must resolve cleanly without panicking.
    for sel_src in [
        "outer",
        "adjacent(outer)",
        "creases(outer)",
        "extreme(+z)",
        "extreme(+x)",
        "plane(z = 0, 1e-3)",
        "plane([1, 1, 0], 0, 1e-3)",
        "kind(elliptic_cylinder)",
    ] {
        let sel = Selector::parse(sel_src).expect(sel_src);
        let res = ev.resolve(&sel).expect("selector must not error cleanly on valid 3D complex");
        if sel_src == "creases(outer)" {
            assert_eq!(res.set.kind, geom::select::EntityKind::Edges);
        } else {
            assert_eq!(res.set.kind, geom::select::EntityKind::Faces);
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 64, failure_persistence: None, ..ProptestConfig::default() })]

    #[test]
    fn fuzz_3d_stacks_sheets_cuts_pml_queries_selectors(
        specs in proptest::collection::vec(prim_spec(), 1..4),
        add_sheet in any::<bool>(),
        thick_sheet in any::<bool>(),
        cut_mode in 0u8..3,
        add_pml in any::<bool>(),
        op_mode in 0u8..3,
    ) {
        let mut m = Model::new_3d();
        let mut reg_ids: Vec<(&'static str, FeatureId)> = vec![];
        let mut first_id = None;
        let mut extras = vec![];

        for (i, sp) in specs.iter().enumerate() {
            let nm = match i { 0 => "p0", 1 => "p1", 2 => "p2", _ => "p3" };
            let fid = match sp {
                PrimSpec::Box(x, y, z, dx, dy, dz) => m.box_(nm, (*x, *y, *z), (x + dx, y + dy, z + dz)),
                PrimSpec::Cyl(x, y, z, r, h) => m.cylinder(nm, (*x, *y, *z), *r, *h),
                PrimSpec::Ellipse(x, y, rx, ry, z, h) => {
                    let e = m.ellipse(&format!("{nm}_e"), (*x, *y), (*rx, *ry), 0.0);
                    m.extrude_along(nm, Axis::Z, e, *z, z + h)
                }
                PrimSpec::Rounded(x, y, dx, dy, r, z, h) => {
                    let rr = m.rounded_rect(&format!("{nm}_r"), (*x, *y), (x + dx, y + dy), *r);
                    m.extrude_along(nm, Axis::Z, rr, *z, z + h)
                }
            };
            if i == 0 {
                first_id = Some(fid);
            } else {
                extras.push(fid);
            }
            reg_ids.push((nm, fid));
        }

        let main = match (first_id, extras.is_empty(), op_mode) {
            (Some(a), false, 1) => vec![("main", m.difference("diff", a, &extras))],
            (Some(a), false, 2) => {
                let mut all = vec![a];
                all.extend(extras);
                vec![("main", m.union("un", &all))]
            }
            _ => reg_ids,
        };
        m.overlay(&main);

        if add_sheet {
            let sr = m.rect("sheet_rect", (-1.0, -1.0), (1.0, 1.0));
            if thick_sheet {
                m.sheet_thick("sh", sr, 0.2, 0.05, 0.0);
            } else {
                m.sheet("sh", sr, 0.2);
            }
        }
        if cut_mode == 1 {
            m.cut("axcut", (0.0, 0.0, 1.0), 0.0, Keep::Above);
        } else if cut_mode == 2 {
            m.cut("obcut", (1.0, 0.0, 1.0), 0.0, Keep::Above);
        }
        if add_pml {
            m.absorbing_layer_auto("pml");
        }

        match m.eval(Tier::Complex) {
            Ok(ev) => verify_evaluated_3d(&ev),
            Err(e) => assert!(!e.0.contains("self-check") && !e.0.contains("internal error"), "{e}"),
        }
    }
}

#[test]
fn curved_bodies_oblique_cut_rotations_and_selectors_pass_phase1_invariants() {
    // 1. Prismatic host + curved sphere, torus, cone, and revolved solid.
    let mut m = Model::new_3d();
    let host = m.box_("host", (-6.0, -6.0, -6.0), (6.0, 6.0, 6.0));
    let sp = m.sphere("sp", (-3.0, 0.0, 0.0), 0.9);
    let tor = m.torus("tor", (2.5, 0.0, 0.0), 1.1, 0.35);
    let cone = m.cone("cone", (0.0, 3.0, -1.0), 0.8, 0.4, 2.0);
    let rev_prof = m.polygon("rev_prof", &[(0.5, 0.0), (0.8, 1.0), (0.3, 2.0)]);
    let rev = m.revolve("rev", rev_prof, (0.0, -3.0, -1.0));
    let ell = m.ellipse("ell", (9.0, 0.0), (1.5, 0.5), 0.0);
    let ellex = m.extrude_along("ellex", Axis::Z, ell, -1.0, 1.0);
    m.overlay(&[("host", host), ("sp", sp), ("tor", tor), ("cone", cone), ("rev", rev), ("ellex", ellex)]);
    let ev = m.eval(Tier::Complex).unwrap();
    verify_evaluated_3d(&ev);
    assert!(ev.resolve(&Selector::parse("kind(elliptic_cylinder)").unwrap()).unwrap().set.ids.len() == 1);

    // 2. Oblique plane + rotated boxes + planar cut + creases + adjacent.
    let mut mp = Model::new_3d();
    let b = mp.box_("b", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
    let br = mp.transform(
        "br",
        b,
        vec![TStep::Rotate {
            axis: Axis::Z,
            deg: Expr::Num(45.0),
            about: [Expr::Num(0.0), Expr::Num(0.0), Expr::Num(0.0)],
        }],
    );
    mp.overlay(&[("br", br)]);
    mp.cut("tilt", (0.0, 1.0, 1.0), 0.0, Keep::Below);
    let evp = mp.eval(Tier::Complex).unwrap();
    verify_evaluated_3d(&evp);
    let tilted_faces = evp.resolve(&Selector::parse("plane([0, 1, 1], 0, 1e-6)").unwrap()).unwrap().set;
    assert_eq!(tilted_faces.ids.len(), 1);
    let adj = evp.resolve(&Selector::parse("adjacent(plane([0, 1, 1], 0, 1e-6))").unwrap()).unwrap().set;
    assert_eq!(adj.ids.len(), 6);
    let creases = evp.resolve(&Selector::parse("creases(plane([0, 1, 1], 0, 1e-6))").unwrap()).unwrap().set;
    assert_eq!(creases.ids.len(), 6);
}
