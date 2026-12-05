// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Regression tests for PR 1 geometry, selector, and 3D meshing fixes:
//! - `G2a-1`: Circular 3D face selection (`name(src.top)` & `boundary(region(Src)) & plane(z=0)`) across
//!   both `mesher3d` and `sheet3d` (`max_r <= r`, never square `4 a^2`), plus `Selector::InBox` face containment.
//! - `BUG-S3-1` & `UX-S3-2`: Thin-layer 3D stack routing (`0.00%` volume loss, `O(Area / h_xy^2)` cells),
//!   `min_layers` Z-subdivision without spurious lattice warning, and per-region `> 1%` volume diff warning.
//! - `UX-S5-1` & `G2a-7`: Narrow coplanar sheet gap (`< 0.5 * h`) recommendation warning (keeping defaults
//!   unchanged) and 0-facet boundary warning when adjacent regions are meshed.

use femcore::meshing::geomdrive::{evaluate, GeomMeshOpts, MeshedGeom};
use femcore::meshing::geomdrive3::mesh_geom_3d;
use femcore::meshing::request::{mesh_request, mesh_request_native, MeshRequest, MesherRequest};
use femcore::meshing::{sheet3d, MeshPlan};
use geom::expr::Expr;
use geom::model::Model;
use geom::select::Selector;
use std::collections::HashMap;

fn tri_area3(pts: &[f64], t: &[u32]) -> f64 {
    let p = |v: u32| {
        [
            pts[3 * v as usize],
            pts[3 * v as usize + 1],
            pts[3 * v as usize + 2],
        ]
    };
    let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let cr = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    0.5 * (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt()
}

fn selected_facet_stats(g: &MeshedGeom, sel: &str) -> (usize, f64, f64) {
    let labs = g
        .select(sel)
        .unwrap_or_else(|e| panic!("select({sel}): {e}"));
    let mut n = 0usize;
    let mut area = 0.0;
    let mut max_r = 0.0_f64;
    for f in 0..g.mesh.n_facets() {
        if labs.contains(&g.mesh.facet_labels[f]) {
            let tri = g.mesh.facet(f);
            n += 1;
            area += tri_area3(&g.mesh.points, tri);
            for &vi in tri {
                let p = g.mesh.point(vi as usize);
                max_r = max_r.max(p[0].hypot(p[1]));
            }
        }
    }
    (n, area, max_r)
}

fn domain_volumes(g: &MeshedGeom) -> HashMap<i32, f64> {
    let m = &g.mesh;
    let mut out = HashMap::new();
    for c in 0..m.n_cells() {
        let v = m.cell(c);
        let p = |id: u32| {
            let s = m.point(id as usize);
            [s[0], s[1], s[2]]
        };
        let (p0, p1, p2, p3) = (p(v[0]), p(v[1]), p(v[2]), p(v[3]));
        let (u, w, q) = (
            [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]],
            [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]],
            [p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]],
        );
        let det = u[0] * (w[1] * q[2] - w[2] * q[1]) - u[1] * (w[0] * q[2] - w[2] * q[0])
            + u[2] * (w[0] * q[1] - w[1] * q[0]);
        assert!(det > 0.0, "non-positive tet {c} det={det:e}");
        *out.entry(m.cell_labels[c]).or_insert(0.0) += det / 6.0;
    }
    out
}

#[test]
fn g2a1_embedded_cylinder_shared_z0_selects_circular_cap_not_square_footprint() {
    let r_host = 50e-3;
    let h_host = 50e-3;
    let r_src = 5e-3;
    let h_src = 5e-3;
    let pi_a2 = std::f64::consts::PI * r_src * r_src;

    let mut m = Model::new_3d();
    let host = m.cylinder("host", (0.0, 0.0, -h_host), r_host, h_host);
    let src = m.cylinder("src", (0.0, 0.0, -h_src), r_src, h_src);
    m.overlay(&[("Host", host), ("Src", src)]);

    // 1. Direct `mesher3d` across coarse-to-fine element sizes must cut the circular rim `r <= 5mm`
    //    on `z = 0` (never the `4 a^2` square footprint of radius `r * sqrt(2) = 7.071mm`).
    for h_test in [20e-3, 10e-3, 5e-3, 3e-3] {
        let ev = evaluate(&m.list).unwrap();
        let g_lat = mesh_geom_3d(ev, &GeomMeshOpts::new(h_test)).unwrap();
        g_lat.mesh.check().unwrap();
        for sel_s in [
            "name(src.top)",
            "from(src, top)",
            "boundary(region(Src)) & plane(z = 0)",
        ] {
            let (nf, area, max_r) = selected_facet_stats(&g_lat, sel_s);
            assert!(nf > 0, "h={h_test}: `{sel_s}` returned 0 facets");
            assert!(
                max_r <= r_src * (1.0 + 1e-6),
                "h={h_test} `{sel_s}`: max_r={max_r:.6e} exceeded circle radius {r_src:.6e} (square footprint regression!)"
            );
            assert!(
                area > 0.85 * pi_a2 && area <= pi_a2 * (1.0 + 1e-6),
                "h={h_test} `{sel_s}`: area={area:.6e} outside inscribed circle bounds vs pi*a^2={pi_a2:.6e}"
            );
        }
    }

    // Fine `h = 3mm` in both `mesher3d` and `sheet3d` converges closely to `pi * a^2`
    let g_lat3 = mesh_geom_3d(evaluate(&m.list).unwrap(), &GeomMeshOpts::new(3e-3)).unwrap();
    let (_, area_lat3, _) = selected_facet_stats(&g_lat3, "name(src.top)");
    assert!(
        (area_lat3 - pi_a2).abs() / pi_a2 < 0.03,
        "mesher3d h=3mm area={area_lat3:.6e} vs {pi_a2:.6e}"
    );

    let (g_sh, _, _) = sheet3d::mesh_sheet_stack_3d_with_pml(
        evaluate(&m.list).unwrap(),
        &MeshPlan::simple(3e-3),
        None,
    )
    .unwrap();
    g_sh.mesh.check().unwrap();
    for sel_s in ["name(src.top)", "boundary(region(Src)) & plane(z = 0)"] {
        let (nf, area, max_r) = selected_facet_stats(&g_sh, sel_s);
        assert!(nf > 0);
        assert!(max_r <= r_src * (1.0 + 1e-6), "sheet3d max_r={max_r:.6e}");
        assert!(
            (area - pi_a2).abs() / pi_a2 < 0.02,
            "sheet3d area={area:.6e} vs {pi_a2:.6e}"
        );
    }
}

#[test]
fn bug_s3_1_and_ux_s3_2_thin_layer_stack_preserves_exact_volume_and_honors_min_layers() {
    // 200 x 200 um wafer stack with a 50 nm thin oxide (`1000:1` aspect ratio against `h = 50 um`).
    let build_thin_wafer = |min_layers: Option<f64>, fine_patch_h: Option<f64>| -> Model {
        let mut m = Model::new_3d();
        let sub = m.box_("sub", (-100e-6, -100e-6, -100e-6), (100e-6, 100e-6, 0.0));
        let ox = m.box_("ox", (-100e-6, -100e-6, 0.0), (100e-6, 100e-6, 50e-9));
        let vac = m.box_("vac", (-100e-6, -100e-6, 50e-9), (100e-6, 100e-6, 100e-6));
        if let Some(fh) = fine_patch_h {
            let patch = m.box_("patch", (-15e-6, -15e-6, 0.0), (15e-6, 15e-6, 50e-9));
            m.overlay(&[("Sub", sub), ("Oxide", ox), ("Patch", patch), ("Vac", vac)]);
            m.size(
                "sz_patch",
                Selector::Region("Patch".into()),
                Some(Expr::Num(fh)),
                None,
                min_layers.map(Expr::Num),
            );
        } else {
            m.overlay(&[("Sub", sub), ("Oxide", ox), ("Vac", vac)]);
            if let Some(ml) = min_layers {
                m.size(
                    "sz_ox",
                    Selector::Region("Oxide".into()),
                    None,
                    None,
                    Some(Expr::Num(ml)),
                );
            }
        }
        m
    };

    let req = MeshRequest {
        h: 50e-6,
        strict_mesh: true,
        ..MeshRequest::default()
    };

    // 1. Plain thin Z-slab (`50 nm < 0.5 * 50 um`): routes to graded prismatic slab mesher with 0.00% volume loss
    //    and `O(Area / h_xy^2)` cells (`< 10_000` tets vs ~1e11 for isotropic 50 nm).
    let m_thin = build_thin_wafer(None, None);
    let (g_thin, rep_thin) = mesh_request(&m_thin.list, &req).unwrap();
    assert!(
        rep_thin.warnings.is_empty(),
        "unexpected warnings on thin stack: {:?}",
        rep_thin.warnings
    );
    assert!(
        g_thin.mesh.n_cells() < 10_000,
        "expected O(Area / h_xy^2) cell count on thin wafer stack, got {}",
        g_thin.mesh.n_cells()
    );
    let vols = domain_volumes(&g_thin);
    let ox_dom = g_thin.domain("Oxide").unwrap();
    let v_ox_cad = 200e-6 * 200e-6 * 50e-9;
    assert!(
        (vols[&ox_dom] - v_ox_cad).abs() / v_ox_cad < 1e-11,
        "thin Oxide volume loss: got {:e} vs {:e}",
        vols[&ox_dom],
        v_ox_cad
    );

    // 2. Explicit `min_layers = 3` on `Oxide`: subdivides `[0, 50 nm]` into >= 3 Z-layers without shrinking XY `h`,
    //    and does NOT emit the "min_layers has no effect" warning!
    let m_ml = build_thin_wafer(Some(3.0), None);
    let (g_ml, rep_ml) = mesh_request(&m_ml.list, &req).unwrap();
    assert!(
        !rep_ml.warnings.iter().any(|w| w.contains("min_layers")),
        "min_layers must be honored without warning on stack model: {:?}",
        rep_ml.warnings
    );
    let mut ox_z_planes: Vec<i64> = Vec::new();
    for c in 0..g_ml.mesh.n_cells() {
        if g_ml.mesh.cell_labels[c] == g_ml.domain("Oxide").unwrap() {
            for &vi in g_ml.mesh.cell(c) {
                let z = g_ml.mesh.point(vi as usize)[2];
                ox_z_planes.push((z / 1e-13).round() as i64);
            }
        }
    }
    ox_z_planes.sort_unstable();
    ox_z_planes.dedup();
    assert!(
        ox_z_planes.len() >= 4,
        "expected >= 3 Z-subslabs (>= 4 Z-planes) inside Oxide for min_layers=3, got {} planes",
        ox_z_planes.len()
    );
    let vols_ml = domain_volumes(&g_ml);
    assert!((vols_ml[&g_ml.domain("Oxide").unwrap()] - v_ox_cad).abs() / v_ox_cad < 1e-11);

    // 3. Localized fine `rule.h < 0.5 * opts.h` on embedded region routes through `z_coarsen` with 0.00% volume loss
    let m_fine = build_thin_wafer(Some(2.0), Some(5e-6));
    let (g_fine, rep_fine) = mesh_request(&m_fine.list, &req).unwrap();
    g_fine.mesh.check().unwrap();
    assert!(
        rep_fine.warnings.is_empty(),
        "unexpected warnings: {:?}",
        rep_fine.warnings
    );
    let vols_fine = domain_volumes(&g_fine);
    let v_patch_cad = 30e-6 * 30e-6 * 50e-9;
    assert!(
        (vols_fine[&g_fine.domain("Patch").unwrap()] - v_patch_cad).abs() / v_patch_cad < 1e-11
    );

    // ADR 11: 0-ULP determinism across thread counts (1 vs 4 threads)
    let m1 = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap()
        .install(|| mesh_request(&m_fine.list, &req).unwrap().0.mesh);
    let m4 = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap()
        .install(|| mesh_request(&m_fine.list, &req).unwrap().0.mesh);
    assert_eq!(m1.points, m4.points);
    assert_eq!(m1.cells, m4.cells);
    assert_eq!(m1.facets, m4.facets);

    // 4. Non-stack curved 3D model (`Sphere` inside `Box`):
    //    - `min_layers` on `Sphere` DOES emit the lattice-fallback `min_layers` warning;
    //    - Coarse straight mesh where small sphere chordal volume differs by `> 1%` emits volume-loss warning!
    let mut m_sph = Model::new_3d();
    let box_h = m_sph.box_("air", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
    let sph = m_sph.sphere("ball", (0.0, 0.0, 0.0), 0.18);
    m_sph.overlay(&[("Air", box_h), ("Ball", sph)]);
    m_sph.size(
        "sz_ball",
        Selector::Region("Ball".into()),
        None,
        None,
        Some(Expr::Num(3.0)),
    );
    let sph_req = MeshRequest {
        h: 0.5,
        mesher: MesherRequest::Simple,
        ..MeshRequest::default()
    };
    let (_, _, _, _, rep_sph, warns_sph) = mesh_request_native(&m_sph.list, &sph_req).unwrap();
    assert!(
        rep_sph.warnings.iter().any(|w| w.contains("min_layers")),
        "expected min_layers fallback warning on non-stack sphere model, got {:?}",
        rep_sph.warnings
    );
    assert!(
        rep_sph
            .warnings
            .iter()
            .any(|w| w.contains("Ball") && w.contains("CAD volume")),
        "expected >1% volume diff warning on coarse straight sphere, got {:?}",
        rep_sph.warnings
    );
    assert_eq!(rep_sph.warnings, warns_sph);
}

#[test]
fn ux_s5_1_narrow_sheet_gap_warns_without_changing_defaults_and_g2a_7_warns_on_zero_facets() {
    // 1. UX-S5-1: Default `MeshPlan::simple` keeps `gap_cells: None` and `singular_edges: None`,
    //    and warns when a coplanar sheet gap `< 0.5 * h` is detected while defaults are unset.
    let def_plan = MeshPlan::simple(40e-6);
    assert!(def_plan.opts.gap_cells.is_none());
    assert!(def_plan.opts.singular_edges.is_none());

    let pt = |x: f64, y: f64| [Expr::Num(x), Expr::Num(y)];
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-200e-6, -200e-6, -100e-6), (200e-6, 200e-6, 0.0));
    let vac = m.box_("vac", (-200e-6, -200e-6, 0.0), (200e-6, 200e-6, 100e-6));
    // 4 um gap (`< 0.5 * 40 um = 20 um`) between two coplanar pads at z = 0
    let p1 = m.polygons(
        "p1_poly",
        vec![vec![
            pt(-80e-6, -40e-6),
            pt(-2e-6, -40e-6),
            pt(-2e-6, 40e-6),
            pt(-80e-6, 40e-6),
        ]],
        vec![],
    );
    let p2 = m.polygons(
        "p2_poly",
        vec![vec![
            pt(2e-6, -40e-6),
            pt(80e-6, -40e-6),
            pt(80e-6, 40e-6),
            pt(2e-6, 40e-6),
        ]],
        vec![],
    );
    m.sheet("pad_left", p1, 0.0);
    m.sheet("pad_right", p2, 0.0);
    m.overlay(&[("substrate", sub), ("vacuum", vac)]);

    let req_def = MeshRequest {
        h: 40e-6,
        ..MeshRequest::default()
    };
    let (_, rep_def) = mesh_request(&m.list, &req_def).unwrap();
    assert!(
        rep_def.warnings.iter().any(|w| {
            w.contains("gap_cells=2.5")
                && w.contains("z_coarsen=True")
                && w.contains("quarter_point")
        }),
        "expected UX-S5-1 narrow sheet gap warning, got {:?}",
        rep_def.warnings
    );

    // Setting `gap_cells` suppresses the ungraded-gap warning
    let req_gc = MeshRequest {
        h: 40e-6,
        gap_cells: Some(2.5),
        z_coarsen: true,
        ..MeshRequest::default()
    };
    let (_, rep_gc) = mesh_request(&m.list, &req_gc).unwrap();
    assert!(
        !rep_gc
            .warnings
            .iter()
            .any(|w| w.contains("default ungraded sheet settings")),
        "unexpected ungraded warning when gap_cells=2.5 is set: {:?}",
        rep_gc.warnings
    );

    // 2. G2a-7: End-to-end `mesh_request` warns when a `LabelMap::boundaries` entry (`RegA|RegB`)
    //    between two meshed 3D regions (connected only via a sub-grid micro-neck on a non-stack model)
    //    has 0 emitted facets in the mesh.
    let mut m_neck = Model::new_3d();
    let b_bot = m_neck.box_("b_bot", (-1.0, -1.0, -1.0), (1.0, 1.0, -0.05));
    let b_top = m_neck.box_("b_top", (-1.0, -1.0, 0.05), (1.0, 1.0, 1.0));
    let neck = m_neck.box_("neck", (-1e-4, -1e-4, -0.05), (1e-4, 1e-4, 0.05));
    let top_u = m_neck.union("top_u", &[b_top, neck]);
    let ball = m_neck.sphere("ball", (0.5, 0.5, -0.5), 0.25);
    m_neck.overlay(&[("RegA", b_bot), ("RegB", top_u), ("Ball", ball)]);
    let (_, rep_missing) = mesh_request(
        &m_neck.list,
        &MeshRequest {
            h: 0.5,
            ..MeshRequest::default()
        },
    )
    .unwrap();
    assert!(
        rep_missing
            .warnings
            .iter()
            .any(|w| w.contains("RegA|RegB") && w.contains("0 facets")),
        "expected G2a-7 0-facet boundary warning for RegA|RegB, got {:?}",
        rep_missing.warnings
    );
}
