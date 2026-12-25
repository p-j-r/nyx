// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Regression tests for 3D periodic surface triangulation congruence in `mesher3d` and `sheet3d` (M3).

use femcore::meshing::geomdrive::{evaluate, MeshedGeom};
use femcore::meshing::{mesh_evaluated, MeshPlan};
use femcore::periodic::match_vertices_for_eval;
use femcore::props::Periodic;
use geom::expr::Expr;
use geom::model::Model;
use geom::select::Selector;
use std::collections::BTreeSet;

fn assert_congruent_periodic_walls(
    g: &MeshedGeom,
    src_sel: &str,
    dst_sel: &str,
    expected_vol: f64,
) {
    let src = g.select(src_sel).expect("resolve source wall");
    let dst = g.select(dst_sel).expect("resolve dest wall");
    let p = Periodic {
        source: src,
        dest: dst.clone(),
        phase: std::f64::consts::FRAC_PI_2,
    };
    let mesh = &g.mesh;
    let m = match_vertices_for_eval(mesh, &p, &g.eval, &g.labels)
        .expect("periodic source and destination wall vertices must match 1-to-1");

    let mut dst_tris: BTreeSet<[u32; 3]> = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if dst.contains(&mesh.facet_labels[f]) {
            let v = mesh.facet(f);
            let mut k = [v[0], v[1], v[2]];
            k.sort_unstable();
            dst_tris.insert(k);
        }
    }
    assert_eq!(
        m.src_facets.len(),
        dst_tris.len(),
        "source and destination periodic facet counts must match"
    );

    let edges = mesh.edges();
    for &fc in &m.src_facets {
        let v = mesh.facet(fc);
        let mut mapped_tri = [m.map[&v[0]], m.map[&v[1]], m.map[&v[2]]];
        mapped_tri.sort_unstable();
        assert!(
            dst_tris.contains(&mapped_tri),
            "source facet {v:?} mapped to {mapped_tri:?} missing from destination boundary"
        );
        for (i, j) in [(0, 1), (1, 2), (0, 2)] {
            let (ma, mb) = (m.map[&v[i]], m.map[&v[j]]);
            assert!(
                edges.binary_search(&(ma.min(mb), ma.max(mb))).is_ok(),
                "mapped edge ({ma}, {mb}) missing from mesh edges"
            );
        }
    }

    let mut vol = 0.0;
    for c in 0..mesh.n_cells() {
        let v = mesh.cell(c);
        let p0 = mesh.point(v[0] as usize);
        let p1 = mesh.point(v[1] as usize);
        let p2 = mesh.point(v[2] as usize);
        let p3 = mesh.point(v[3] as usize);
        let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
        let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
        let d = [p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]];
        vol += (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0])
            + a[2] * (b[0] * d[1] - b[1] * d[0]))
            / 6.0;
    }
    assert!(
        (vol - expected_vol).abs() <= 1e-10 * expected_vol,
        "meshed volume {vol:.6e} differs from exact volume {expected_vol:.6e}"
    );
}

#[test]
fn m3_periodic_walls_congruent_with_and_without_crossing_sheets() {
    let u = 1e-6;
    let (d, b, t) = (200.0 * u, 200.0 * u, 300.0 * u);
    let exact_vol = d * b * (2.0 * t);

    for case in ["no sheet", "strip only", "strip + ground"] {
        for h_um in [40.0, 20.0] {
            let mut m = Model::new_3d();
            if case != "no sheet" {
                let r = m.rect("strip", (-d / 2.0, 0.0), (d / 2.0, 5.0 * u));
                m.sheet("s_strip", r, 0.0);
            }
            if case == "strip + ground" {
                let r = m.rect("gnd", (-d / 2.0, 11.0 * u), (d / 2.0, b));
                m.sheet("s_gnd", r, 0.0);
            }
            let si = m.box_("si_sub", (-d / 2.0, 0.0, -t), (d / 2.0, b, 0.0));
            let vt = m.box_("vac_top", (-d / 2.0, 0.0, 0.0), (d / 2.0, b, t));
            m.overlay(&[("Si", si), ("VacTop", vt)]);
            m.periodic(
                "per_x",
                Selector::parse(&format!("outer & plane(x = {:e})", -d / 2.0)).unwrap(),
                Selector::parse(&format!("outer & plane(x = {:e})", d / 2.0)).unwrap(),
                (Expr::Num(d), Expr::Num(0.0), Expr::Num(0.0)),
            );

            let ev = evaluate(&m.list).expect("evaluate M3 geometry");
            let mut plan = MeshPlan::simple(h_um * u);
            plan.opts.gap_cells = Some(2.5);
            plan.opts.z_coarsen = true;
            plan.opts.max_cells = Some(3_000_000);
            plan.opts.dz_min = Some(5.0 * u);
            plan.opts.max_z_slabs = Some(24);
            plan.opts.z_growth_ratio = Some(1.5);

            let g = mesh_evaluated(ev, &plan)
                .unwrap_or_else(|e| panic!("M3 meshing failed for case={case:?} h={h_um} um: {e}"));
            assert_congruent_periodic_walls(
                &g,
                "outer & plane(x = -1e-4)",
                "outer & plane(x = 1e-4)",
                exact_vol,
            );
        }
    }
}
