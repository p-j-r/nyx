// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Golden models: the JSON feature lists in `golden/` evaluate to the regions and closed-form areas in `*.expected.json`.
//! `GEOM_WRITE_GOLDEN=1 cargo test --test goldens` rewrites the files from `tests/common`.

#[allow(unused_imports)]
use crate::common;
use crate::common::*;
use geom::eval::Tier;
use geom::math::{norm3, sub3};
use geom::model::FeatureList;
use std::path::PathBuf;

fn dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("golden")
}

#[test]
fn write_goldens_when_asked() {
    if std::env::var("GEOM_WRITE_GOLDEN").is_err() {
        return;
    }
    for g in all_models() {
        let ev = g.model.eval(Tier::Complex).unwrap_or_else(|e| panic!("{}: eval failed: {e}", g.name));
        let cx = ev.complex();
        cx.check().unwrap_or_else(|e| panic!("{}: check failed: {e}", g.name));
        assert!(ev.warnings.is_empty(), "{}: {:?}", g.name, ev.warnings);
        let mut e = g.expected.clone();
        let tol = e.rel_tol.unwrap_or(1e-10);
        let names: Vec<&str> = ev.regions().iter().map(|r| r.name.as_str()).collect();
        let want: Vec<&str> = e.regions.iter().map(|r| r.0.as_str()).collect();
        assert_eq!(names, want, "{}: regions", g.name);
        for (r, (n, a)) in ev.regions().iter().zip(&e.regions) {
            if *a == 0.0 {
                assert_eq!(r.measure, 0.0, "{}: region {n}: expected 0.0 measure, got {}", g.name, r.measure);
            } else {
                assert!(
                    (r.measure - a).abs() <= tol * a,
                    "{}: region {n}: measure {} vs closed form {a} (tol={tol:e})",
                    g.name,
                    r.measure
                );
            }
        }
        e.facet_count = cx.facet_count();
        e.edge3_count = ev.edges3().len();
        e.vertex_count = ev.vertices().len();
        e.total_facet_measure = (0..cx.facet_count() as u32).map(|i| cx.facet_measure(i)).sum();
        if e.expect_plc3 {
            assert!(ev.complex3().is_some(), "{}: expected Complex3", g.name);
            ev.tagged_plc()
                .unwrap_or_else(|| panic!("{}: expected TaggedPlc", g.name))
                .watertight_check()
                .unwrap_or_else(|err| panic!("{}: watertight_check: {err}", g.name));
        }
        if e.names.is_empty() {
            let mut n: Vec<String> = if g.model.list.dim == 3 {
                ev.faces().iter().map(|x| x.name.clone()).collect()
            } else {
                ev.edges().iter().map(|x| x.name.clone()).collect()
            };
            n.sort();
            n.dedup();
            e.names = n;
        }
        std::fs::write(
            dir().join(format!("{}.json", g.name)),
            serde_json::to_string_pretty(&g.model.list).unwrap() + "\n",
        )
        .unwrap();
        std::fs::write(
            dir().join(format!("{}.expected.json", g.name)),
            serde_json::to_string_pretty(&e).unwrap() + "\n",
        )
        .unwrap();
    }
}

#[test]
fn golden_models_match_their_invariants() {
    for g in all_models() {
        let list: FeatureList =
            serde_json::from_str(&std::fs::read_to_string(dir().join(format!("{}.json", g.name))).unwrap()).unwrap();
        assert_eq!(list, g.model.list, "{}: file differs from the builder", g.name);
        let exp: Expected =
            serde_json::from_str(&std::fs::read_to_string(dir().join(format!("{}.expected.json", g.name))).unwrap())
                .unwrap();
        assert_eq!(exp.regions.len(), g.expected.regions.len(), "{}: region table length mismatch", g.name);
        for ((en, ea), (gn, ga)) in exp.regions.iter().zip(&g.expected.regions) {
            assert_eq!(en, gn, "{}: region name mismatch against builder", g.name);
            assert!(
                (ea - ga).abs() <= 1e-12 * ga.abs().max(1.0),
                "{}: region {en} expected value {ea} drifted from builder {ga}",
                g.name
            );
        }
        if !g.expected.names.is_empty() {
            assert_eq!(exp.names, g.expected.names, "{}: expected names mismatch against builder", g.name);
        }
        let ev = geom::eval::Evaluator::new().eval(&list, Tier::Complex).unwrap();
        let cx = ev.complex();
        cx.check().unwrap();
        assert!(ev.warnings.is_empty(), "{}: {:?}", g.name, ev.warnings);
        let lm = ev.label_map().unwrap();
        assert_eq!(lm.domains.len(), exp.regions.len(), "{}: label_map domains", g.name);
        let tol = exp.rel_tol.unwrap_or(1e-10);
        let names: Vec<&str> = ev.regions().iter().map(|r| r.name.as_str()).collect();
        let want: Vec<&str> = exp.regions.iter().map(|r| r.0.as_str()).collect();
        assert_eq!(names, want, "{}: regions", g.name);
        for (r, (n, a)) in ev.regions().iter().zip(&exp.regions) {
            if *a == 0.0 {
                assert_eq!(r.measure, 0.0, "{}: region {n}: expected 0.0 vs {}", g.name, r.measure);
            } else {
                assert!(
                    (r.measure - a).abs() <= tol * a,
                    "{}: region {n}: area/volume {} vs closed form {a} (tol={tol:e})",
                    g.name,
                    r.measure
                );
            }
        }
        assert_eq!(cx.facet_count(), exp.facet_count, "{}: facet_count", g.name);
        assert_eq!(ev.edges3().len(), exp.edge3_count, "{}: edge3_count", g.name);
        assert_eq!(ev.vertices().len(), exp.vertex_count, "{}: vertex_count", g.name);
        let total_measure: f64 = (0..cx.facet_count() as u32).map(|i| cx.facet_measure(i)).sum();
        let measure_tol = tol.max(1e-9);
        assert!(
            (total_measure - exp.total_facet_measure).abs() <= measure_tol * exp.total_facet_measure.max(1.0),
            "{}: total_facet_measure {total_measure} vs {} (tol={measure_tol:e})",
            g.name,
            exp.total_facet_measure
        );
        let mut en: Vec<String> = (0..cx.facet_count() as u32).map(|i| cx.facet_name(i).to_string()).collect();
        en.sort();
        en.dedup();
        assert_eq!(en, exp.names, "{}: boundary names", g.name);

        let diag = ev.bounds().diagonal();
        if exp.expect_plc3 {
            let c3 = ev.complex3().unwrap_or_else(|| panic!("{}: expected Complex3", g.name));
            assert!(!c3.faces.is_empty(), "{}: empty Complex3 faces", g.name);
            let plc = ev.tagged_plc().unwrap_or_else(|| panic!("{}: expected TaggedPlc", g.name));
            plc.watertight_check().unwrap_or_else(|e| panic!("{}: watertight_check: {e}", g.name));
            for c in &plc.corners {
                let d = norm3(sub3(plc.verts[c.v as usize], c.p_exact));
                assert!(d <= 1e-9 * diag.max(1.0), "{}: corner {:?} snap residual {d:e}", g.name, c.corner_id);
            }
        }
        let mesh = ev.tessellate(1e-2 * diag.max(1e-6));
        assert!(!mesh.tris.is_empty() && !mesh.points.is_empty(), "{}: empty tessellation", g.name);
    }
}
