// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

use std::collections::BTreeMap;

use geom::eval::{Evaluator, Tier};
use geom::model::{Axis, Model};
use geom::select::Selector;
use geom::step_export::{
    export_evaluated_to_step, export_evaluated_to_step_string, validate_step_bytes, StepExportOptions, StepSchema,
};
use geom::surface3::{CornerId, CreaseId, FaceId, PlcCorner, PlcCreaseEdge, PlcTri, SurfaceId, TaggedPlc};

#[test]
fn step_export_is_deterministic_across_repeated_runs() {
    let mut m = Model::new_3d();
    let b = m.box_("b", (-2.0, -0.5, 0.0), (-1.0, 0.5, 1.0));
    let cyl = m.cylinder("cyl", (0.5, 0.0, 0.0), 0.4, 1.2);
    let sph = m.sphere("sph", (2.2, 0.0, 0.5), 0.45);
    let tor = m.torus("tor", (4.5, 0.0, 0.5), 0.8, 0.25);
    // Insert overlay items out of alphabetical order to confirm BTreeMap canonical ordering.
    m.overlay(&[("z_torus", tor), ("a_box", b), ("m_sphere", sph), ("c_cylinder", cyl)]);
    let ev = m.eval(Tier::Complex).expect("eval");

    let opts = StepExportOptions {
        schema: StepSchema::Ap242,
        product_name: "determinism'assembly".to_string(),
        author: "nyx-ci".to_string(),
        organization: "nyx".to_string(),
        validate: true,
    };

    let out1 = export_evaluated_to_step(&ev, &opts).expect("export 1");
    let out2 = export_evaluated_to_step(&ev, &opts).expect("export 2");
    assert_eq!(out1.step_bytes, out2.step_bytes);
    assert_eq!(out1.report, out2.report);
    assert_eq!(out1.report.solid_count, 4);
    assert_eq!(out1.report.open_loops, 0);
    assert_eq!(out1.report.non_opposite_shared_edges, 0);
    assert_eq!(out1.report.faceted_faces, 0);
    assert_eq!(out1.report.euler_chars["a_box"], 2);
    assert_eq!(out1.report.euler_chars["c_cylinder"], 2);
    assert_eq!(out1.report.euler_chars["m_sphere"], 2);
    assert_eq!(out1.report.euler_chars["z_torus"], 0);

    // Apostrophe in product name must be escaped cleanly in Part-21 ('').
    let txt = export_evaluated_to_step_string(&ev, &opts).expect("export string");
    assert!(txt.contains("determinism''assembly"));
    assert!(txt.contains("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"));
}

#[test]
fn step_export_all_extrude_axes_with_holes_and_ellipse() {
    let mut m = Model::new_3d();
    let mut bodies = Vec::new();
    for (idx, axis) in [Axis::X, Axis::Y, Axis::Z].into_iter().enumerate() {
        let base = idx as f64 * 5.0;
        let plate_2d = m.rect(&format!("plate_{idx}"), (base, 0.0), (base + 2.0, 2.0));
        let hole_2d = m.circle(&format!("hole_{idx}"), (base + 1.0, 1.0), 0.4);
        let ring_2d = m.difference(&format!("ring_{idx}"), plate_2d, &[hole_2d]);
        let body = m.extrude_along(&format!("extr_{idx}"), axis, ring_2d, 0.0, 0.8);
        bodies.push(body);
    }
    let e2d = m.ellipse("ell_prof", (-3.0, 0.0), (0.8, 0.4), 20.0);
    let e3d = m.extrude_along("ell_extr", Axis::Z, e2d, 0.0, 1.0);

    m.overlay(&[("axis_x", bodies[0]), ("axis_y", bodies[1]), ("axis_z", bodies[2]), ("ell_tube", e3d)]);

    let ev = m.eval(Tier::Complex).expect("eval");
    let out = export_evaluated_to_step(&ev, &StepExportOptions::default()).expect("step export");
    let txt = std::str::from_utf8(&out.step_bytes).unwrap();

    assert_eq!(out.report.solid_count, 4);
    assert_eq!(out.report.open_loops, 0);
    assert_eq!(out.report.non_opposite_shared_edges, 0);
    assert_eq!(out.report.faceted_faces, 0);
    assert_eq!(out.report.euler_chars["axis_x"], 0);
    assert_eq!(out.report.euler_chars["axis_y"], 0);
    assert_eq!(out.report.euler_chars["axis_z"], 0);
    assert_eq!(out.report.euler_chars["ell_tube"], 2);
    assert!(txt.contains("ELLIPSE("));
    assert!(txt.contains("CYLINDRICAL_SURFACE("));
}

#[test]
fn step_export_hard_curved_booleans_and_cylinder_fillet_and_partial_revolve() {
    // 1. Orthogonal Cylinder(Z) minus Cylinder(X): curved saddle intersection (B_SPLINE_CURVE_WITH_KNOTS)
    {
        let mut m = Model::new_3d();
        let cz = m.cylinder("cz", (0.0, 0.0, -1.0), 0.7, 2.0);
        let cx = m.cylinder_along("cx", Axis::X, (-1.5, 0.0, 0.0), 0.3, 3.0);
        let diff = m.difference("tee", cz, &[cx]);
        m.overlay(&[("tee", diff)]);
        let ev = m.eval(Tier::Complex).expect("eval tee");
        let out = export_evaluated_to_step(&ev, &StepExportOptions::default()).expect("step tee");
        let txt = std::str::from_utf8(&out.step_bytes).unwrap();
        assert_eq!(out.report.open_loops, 0);
        assert_eq!(out.report.non_opposite_shared_edges, 0);
        assert_eq!(out.report.euler_chars["tee"], 0);
        assert!(txt.contains("CYLINDRICAL_SURFACE("));
        assert!(txt.contains("B_SPLINE_CURVE_WITH_KNOTS("));
    }

    // 2. Sphere - Box, Cone - Box, Torus - Box, and Box - internal Sphere (BREP_WITH_VOIDS)
    {
        let mut m = Model::new_3d();
        let sph = m.sphere("sph", (-4.0, 0.0, 0.0), 0.8);
        let cut_s = m.box_("cut_s", (-4.0, -2.0, -2.0), (-2.0, 2.0, 2.0));
        let hemi = m.difference("hemi", sph, &[cut_s]);

        let cone = m.cone("cone", (0.0, 0.0, 0.0), 0.8, 0.25, 1.4);
        let cut_c = m.box_("cut_c", (0.2, -2.0, -1.0), (2.0, 2.0, 2.0));
        let clipped_cone = m.difference("clipped_cone", cone, &[cut_c]);

        let tor = m.torus("tor", (4.0, 0.0, 0.0), 0.9, 0.25);
        let cut_t = m.box_("cut_t", (4.0, -2.0, -2.0), (6.0, 2.0, 2.0));
        let half_tor = m.difference("half_tor", tor, &[cut_t]);

        let outer_bx = m.box_("outer_bx", (7.0, -1.0, -1.0), (9.0, 1.0, 1.0));
        let cavity = m.sphere("cavity", (8.0, 0.0, 0.0), 0.4);
        let hollow_bx = m.difference("hollow_bx", outer_bx, &[cavity]);

        m.overlay(&[("hemi", hemi), ("clipped_cone", clipped_cone), ("half_tor", half_tor), ("hollow_bx", hollow_bx)]);
        let ev = m.eval(Tier::Complex).expect("eval hard booleans");
        let out = export_evaluated_to_step(&ev, &StepExportOptions::default()).expect("step hard booleans");
        let txt = std::str::from_utf8(&out.step_bytes).unwrap();
        assert_eq!(out.report.solid_count, 4);
        assert_eq!(out.report.open_loops, 0);
        assert_eq!(out.report.non_opposite_shared_edges, 0);
        assert_eq!(out.report.euler_chars["hemi"], 2);
        assert_eq!(out.report.euler_chars["clipped_cone"], 2);
        assert_eq!(out.report.euler_chars["half_tor"], 2);
        assert_eq!(out.report.euler_chars["hollow_bx"], 4);
        assert!(txt.contains("SPHERICAL_SURFACE("));
        assert!(txt.contains("CONICAL_SURFACE("));
        assert!(txt.contains("TOROIDAL_SURFACE("));
        assert!(txt.contains("BREP_WITH_VOIDS("));
    }

    // 3. Cylinder top-rim Fillet3d (Toroidal fillet) + Partial 90-deg RevolvedSector
    {
        let mut m = Model::new_3d();
        let cyl = m.cylinder("cyl", (0.0, 0.0, 0.0), 0.8, 1.5);
        let cyl_fil = m.fillet_3d("cyl_fil", cyl, Selector::parse("creases(extreme(+z))").unwrap(), 0.12);

        let prof = m.rect("sec_prof", (2.5, 0.0), (3.2, 1.0));
        let rev = m.revolve_sector("rev90", Axis::Z, prof, (2.0, 0.0, 0.0), 15.0, 90.0);

        m.overlay(&[("filleted_cyl", cyl_fil), ("sector90", rev)]);
        let ev = m.eval(Tier::Complex).expect("eval fillet/revolve");
        let out = export_evaluated_to_step(&ev, &StepExportOptions::default()).expect("step fillet/revolve");
        let txt = std::str::from_utf8(&out.step_bytes).unwrap();
        assert_eq!(out.report.solid_count, 2);
        assert_eq!(out.report.open_loops, 0);
        assert_eq!(out.report.non_opposite_shared_edges, 0);
        assert_eq!(out.report.euler_chars["filleted_cyl"], 2);
        assert_eq!(out.report.euler_chars["sector90"], 2);
        assert!(txt.contains("TOROIDAL_SURFACE("));
        assert!(txt.contains("CYLINDRICAL_SURFACE("));
    }
}

#[test]
fn step_export_import_plc_warns_and_validator_rejects_corrupted_step() {
    let verts = vec![
        [-0.25, -0.25, -0.25],
        [0.25, -0.25, -0.25],
        [0.25, 0.25, -0.25],
        [-0.25, 0.25, -0.25],
        [-0.25, -0.25, 0.25],
        [0.25, -0.25, 0.25],
        [0.25, 0.25, 0.25],
        [-0.25, 0.25, 0.25],
    ];
    let raw_tris = [
        ([0, 3, 2], 0),
        ([0, 2, 1], 0),
        ([4, 5, 6], 1),
        ([4, 6, 7], 1),
        ([0, 1, 5], 2),
        ([0, 5, 4], 2),
        ([3, 7, 6], 3),
        ([3, 6, 2], 3),
        ([0, 4, 7], 4),
        ([0, 7, 3], 4),
        ([1, 2, 6], 5),
        ([1, 6, 5], 5),
    ];
    let tris = raw_tris
        .into_iter()
        .map(|(v, fid)| PlcTri {
            v,
            face_id: FaceId(fid),
            surface_id: SurfaceId(fid),
            region_pos: None,
            region_neg: Some(0),
            is_sheet: false,
        })
        .collect();
    let corners: Vec<PlcCorner> = verts
        .iter()
        .enumerate()
        .map(|(i, &p)| PlcCorner { v: i as u32, corner_id: CornerId(i as u32), p_exact: p })
        .collect();
    let plc = TaggedPlc {
        verts,
        tris,
        creases: vec![PlcCreaseEdge { v: [0, 1], crease_id: CreaseId(0), is_periodic_twin: None }],
        corners,
    };
    let mut assets = BTreeMap::new();
    assets.insert("b3:test_cube".to_string(), plc);

    let mut m = Model::new_3d();
    let part = m.import_plc("imported", "b3:test_cube", "imported", 1.0);
    m.overlay(&[("imported_box", part)]);
    let ev = Evaluator::new().with_plc_assets(assets).eval(&m.list, Tier::Complex).expect("eval import");

    let out = export_evaluated_to_step(&ev, &StepExportOptions::default()).expect("export import");
    assert_eq!(out.report.solid_count, 1);
    assert_eq!(out.report.open_loops, 0);
    assert_eq!(out.report.non_opposite_shared_edges, 0);
    assert!(out.report.faceted_faces > 0);
    assert_eq!(out.report.euler_chars["imported_box"], 2);
    assert!(
        out.warnings.iter().any(|w| w.contains("TaggedPlc") && w.contains("imported_box")),
        "expected TaggedPlc warning, got {:?}",
        out.warnings
    );

    // Negative validator checks.
    assert!(validate_step_bytes(b"ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\nENDSEC;\n").is_err());
    assert!(validate_step_bytes(b"NOT_STEP").is_err());
    let valid_txt = std::str::from_utf8(&out.step_bytes).unwrap();
    let dup = valid_txt.replacen("#11=", "#10=", 1);
    assert!(validate_step_bytes(dup.as_bytes()).is_err(), "duplicate entity ID must fail");
}
