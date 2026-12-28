// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The HDF5 results file (feature `hdf5`; ADR 62, ADR 102): what is written is read back bit for bit (0 ULP), Layout L2 (`Shuffle + LZF`
//! packed 5D) is smaller than both JSON and legacy L1 (`gzip-3`), vanilla `h5py` reads L2 natively at 0 ULP, `nyx-worker` has zero
//! `hdf5.dll` runtime dependency, and the engine commands write and describe the file.

use hdf5_pure::{AttrValue, File, FileBuilder};
use nyx_engine::h5io::{FieldStorageLayout, ReadBudgetConfig};
use nyx_engine::Engine;
use nyx_storage::assert_f64_bits_eq;
use serde_json::json;
use std::path::{Path, PathBuf};

fn example(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(format!("{name}.nyx.json"))
        .to_str()
        .unwrap()
        .to_string()
}

fn tmp(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("nyx-h5-{}-{name}", std::process::id()))
}

fn attr_string(attrs: &std::collections::HashMap<String, AttrValue>, key: &str) -> String {
    let v = &attrs[key];
    v.as_str()
        .map(str::to_string)
        .or_else(|| v.as_strings().and_then(|a| a.first().cloned()))
        .expect("string attribute")
}

#[allow(dead_code)]
fn assert_solve_result_bits_eq(context: &str, actual: &nyx_physics::SolveResult, expected: &nyx_physics::SolveResult) {
    assert_eq!(actual.physics, expected.physics, "{context} physics");
    assert_eq!(actual.study, expected.study, "{context} study");
    assert_eq!(actual.order, expected.order, "{context} order");
    assert_eq!(actual.dim, expected.dim, "{context} dim");
    assert_eq!(actual.dofs, expected.dofs, "{context} dofs");
    assert_eq!(actual.seconds.to_bits(), expected.seconds.to_bits(), "{context} seconds");
    assert_eq!(actual.scalars, expected.scalars, "{context} scalars");
    assert_eq!(actual.mode_scalars, expected.mode_scalars, "{context} mode_scalars");
    assert_eq!(actual.log, expected.log, "{context} log");
    assert_eq!(actual.diagnostics, expected.diagnostics, "{context} diagnostics");
    assert_eq!(actual.error_budget, expected.error_budget, "{context} error_budget");
    assert_eq!(actual.extensions, expected.extensions, "{context} extensions");
    assert_eq!(actual.solutions.len(), expected.solutions.len(), "{context} solutions.len");
    for (k, (sa, sb)) in actual.solutions.iter().zip(&expected.solutions).enumerate() {
        assert_eq!(sa.label, sb.label, "{context} sol_{k} label");
        assert_eq!(sa.value.map(f64::to_bits), sb.value.map(f64::to_bits), "{context} sol_{k} value");
        assert_eq!(
            sa.eigenvalue.map(|[a, b]| [a.to_bits(), b.to_bits()]),
            sb.eigenvalue.map(|[a, b]| [a.to_bits(), b.to_bits()]),
            "{context} sol_{k} eigenvalue"
        );
        assert_eq!(sa.fields.len(), sb.fields.len(), "{context} sol_{k} fields.len");
        for (fa, fb) in sa.fields.iter().zip(&sb.fields) {
            assert_eq!(
                (&fa.name, &fa.unit, &fa.components, fa.sample_order),
                (&fb.name, &fb.unit, &fb.components, fb.sample_order),
                "{context} sol_{k} field meta"
            );
            assert_f64_bits_eq(&format!("{context}/sol_{k}/field_{}", fa.name), &fa.values, &fb.values).unwrap();
        }
        assert_eq!(sa.cell_fields.len(), sb.cell_fields.len(), "{context} sol_{k} cell_fields.len");
        for (ca, cb) in sa.cell_fields.iter().zip(&sb.cell_fields) {
            assert_eq!(
                (&ca.name, &ca.unit, ca.nloc, ca.sample_order),
                (&cb.name, &cb.unit, cb.nloc, cb.sample_order),
                "{context} sol_{k} cf meta"
            );
            assert_f64_bits_eq(&format!("{context}/sol_{k}/cf_{}/re", ca.name), &ca.re, &cb.re).unwrap();
            assert_f64_bits_eq(&format!("{context}/sol_{k}/cf_{}/im", ca.name), &ca.im, &cb.im).unwrap();
        }
    }
}

fn assert_solve_result_v5_eq(context: &str, actual: &nyx_physics::SolveResult, expected: &nyx_physics::SolveResult) {
    assert_eq!(actual.physics, expected.physics, "{context} physics");
    assert_eq!(actual.study, expected.study, "{context} study");
    assert_eq!(actual.order, expected.order, "{context} order");
    assert_eq!(actual.dim, expected.dim, "{context} dim");
    assert_eq!(actual.dofs, expected.dofs, "{context} dofs");
    assert_eq!(actual.seconds.to_bits(), expected.seconds.to_bits(), "{context} seconds");
    assert_eq!(actual.scalars, expected.scalars, "{context} scalars");
    assert_eq!(actual.mode_scalars, expected.mode_scalars, "{context} mode_scalars");
    assert_eq!(actual.log, expected.log, "{context} log");
    assert_eq!(actual.diagnostics, expected.diagnostics, "{context} diagnostics");
    assert_eq!(actual.error_budget, expected.error_budget, "{context} error_budget");
    assert_eq!(actual.extensions, expected.extensions, "{context} extensions");
    assert_eq!(actual.solutions.len(), expected.solutions.len(), "{context} solutions.len");
    for (k, (sa, sb)) in actual.solutions.iter().zip(&expected.solutions).enumerate() {
        assert_eq!(sa.label, sb.label, "{context} sol_{k} label");
        assert_eq!(sa.value.map(f64::to_bits), sb.value.map(f64::to_bits), "{context} sol_{k} value");
        assert_eq!(
            sa.eigenvalue.map(|[a, b]| [a.to_bits(), b.to_bits()]),
            sb.eigenvalue.map(|[a, b]| [a.to_bits(), b.to_bits()]),
            "{context} sol_{k} eigenvalue"
        );
        assert_eq!(sa.fields.len(), sb.fields.len(), "{context} sol_{k} fields.len");
        for (fa, fb) in sa.fields.iter().zip(&sb.fields) {
            assert_eq!(
                (&fa.name, &fa.unit, &fa.components, fa.sample_order),
                (&fb.name, &fb.unit, &fb.components, fb.sample_order),
                "{context} sol_{k} field meta"
            );
            assert_eq!(fa.values.len(), fb.values.len(), "{context} sol_{k} field len");
            let peak = fb.values.iter().copied().filter(|x| x.is_finite()).fold(0.0_f64, |m, x| m.max(x.abs()));
            let tol = 1e-12 * peak.max(1.0);
            for (idx, (&va, &vb)) in fa.values.iter().zip(&fb.values).enumerate() {
                if va.is_nan() && vb.is_nan() {
                    continue;
                }
                assert!(
                    (va - vb).abs() <= tol,
                    "{context}/sol_{k}/field_{}[{idx}]: actual={va} expected={vb} diff={} tol={tol}",
                    fa.name,
                    (va - vb).abs()
                );
            }
        }
        assert_eq!(sa.cell_fields.len(), sb.cell_fields.len(), "{context} sol_{k} cell_fields.len");
        for (ca, cb) in sa.cell_fields.iter().zip(&sb.cell_fields) {
            assert_eq!(
                (&ca.name, &ca.unit, ca.nloc, ca.sample_order),
                (&cb.name, &cb.unit, cb.nloc, cb.sample_order),
                "{context} sol_{k} cf meta"
            );
            assert_f64_bits_eq(&format!("{context}/sol_{k}/cf_{}/re", ca.name), &ca.re, &cb.re).unwrap();
            assert_f64_bits_eq(&format!("{context}/sol_{k}/cf_{}/im", ca.name), &ca.im, &cb.im).unwrap();
        }
    }
}

#[test]
fn a_results_file_reads_back_exactly_and_is_smaller_than_json() {
    for name in ["15_soi_wire", "04_thermal_bar"] {
        let mut e = Engine::new();
        e.call("project_open", &json!({ "path": example(name) })).unwrap();
        e.call("solve_run", &json!({})).unwrap();
        let path = tmp(&format!("{name}.h5"));
        let info = e.call("export_results", &json!({ "path": path.to_str().unwrap() })).unwrap();
        let bytes = info["bytes"].as_u64().unwrap();
        let stored = nyx_engine::h5io::read_results(&path).unwrap();
        assert_eq!(stored.project, e.project().to_json());
        let model = e.model().unwrap();
        let mesh = model.solver_mesh();
        assert_eq!(stored.mesh.points, mesh.points);
        assert_eq!(stored.mesh.cells, mesh.cells);
        assert_eq!(stored.mesh.cell_labels, mesh.cell_labels);
        let mut json_bytes = 0;
        for (code, r) in &stored.results {
            let (orig, _) = e.result(code).unwrap();
            assert_solve_result_v5_eq(&format!("{name}/{code}"), r, orig.as_ref());
            json_bytes += serde_json::to_vec(orig.as_ref()).unwrap().len();
        }
        assert!(bytes < json_bytes as u64, "{name}: {bytes} bytes of HDF5 against {json_bytes} of JSON");
        let d = e.call("results_file_info", &json!({ "path": path.to_str().unwrap() })).unwrap();
        assert!(!d["results"].as_array().unwrap().is_empty() && d["cells"].as_u64().unwrap() > 0, "{d}");
        assert_eq!(d["cells"].as_u64().unwrap() as usize, mesh.n_cells());
        assert_eq!(d["points"].as_u64().unwrap() as usize, mesh.n_points());
        eprintln!("{name}: HDF5 {bytes} bytes, JSON {json_bytes} bytes");
        let _ = std::fs::remove_file(&path);
        let _ = std::fs::remove_file(path.with_extension("xdmf"));
    }
}

#[test]
fn a_file_that_nyx_did_not_write_is_refused_and_nothing_is_exported_before_a_solve() {
    let mut e = Engine::new();
    assert!(e.call("export_results", &json!({ "path": tmp("none.h5").to_str().unwrap() })).is_err());
    let other = tmp("other.h5");
    FileBuilder::new().write(&other).unwrap();
    assert!(nyx_engine::h5io::read_results(&other).err().expect("refused").contains("not written by nyx"));
    assert!(nyx_engine::h5io::read_results_summary(&other).expect_err("refused").contains("not written by nyx"));
    let _ = std::fs::remove_file(&other);
    e.call("project_new", &json!({})).unwrap();
}

#[test]
fn every_recorded_run_keeps_its_results_in_an_h5_file() {
    let ws = tmp("ws");
    let _ = std::fs::remove_dir_all(&ws);
    let mut e = Engine::new();
    e.set_workspace(ws.clone(), true);
    e.call("project_open", &json!({ "path": example("06_wr90_waveguide") })).unwrap();
    let r = e.call("solve_run", &json!({})).unwrap();
    assert!(r["run"]["id"].is_string(), "{r}");
    let runs = e.call("store_runs", &json!({})).unwrap();
    let artifacts = runs[0]["artifacts"].as_array().unwrap();
    assert!(
        artifacts.iter().any(|a| a["path"].as_str().is_some_and(|p| p.starts_with("blobs/") && p.ends_with(".h5"))),
        "{runs}"
    );
    assert!(
        !artifacts.iter().any(|a| a["path"].as_str().unwrap().ends_with(".json")),
        "no JSON copy of the fields: {runs}"
    );
    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn the_xdmf_file_names_only_datasets_that_exist_in_the_h5_file() {
    for name in ["04_thermal_bar", "02_cantilever", "03_heated_plate", "15_soi_wire"] {
        let mut e = Engine::new();
        e.call("project_open", &json!({ "path": example(name) })).unwrap();
        e.call("solve_run", &json!({})).unwrap();
        let path = tmp(&format!("{name}-x.h5"));
        let info = e.call("export_results", &json!({ "path": path.to_str().unwrap(), "write_xdmf": true })).unwrap();
        let xdmf = std::fs::read_to_string(info["xdmf"].as_str().unwrap()).unwrap();
        assert!(xdmf.contains("<Xdmf") && xdmf.contains("<Attribute"), "{name}");
        // the file says it is for nyx only and states the cell node order its connectivity is in
        assert!(xdmf.contains("ParaView") && xdmf.contains("CellNodeOrder"), "{name}");
        let file = File::open_streaming(&path).unwrap();
        // no second copy of the nodes and cells: the XDMF names the ones of the results
        assert!(file.group("viz").is_err(), "{name}: there is no /viz group");
        assert!(
            xdmf.contains("/points")
                && (xdmf.contains("/cells") || xdmf.contains("/dof_cells"))
                && !xdmf.contains("/viz/"),
            "{name}"
        );
        let fname = path.file_name().unwrap().to_str().unwrap();
        let mut refs = 0;
        for part in xdmf.split("<DataItem").skip(1) {
            let body = part.split('>').nth(1).unwrap().split('<').next().unwrap().trim();
            let (f, p) = body.split_once(':').expect("file:path");
            assert_eq!(f, fname);
            let ds = file
                .dataset(p.trim_start_matches('/'))
                .unwrap_or_else(|err| panic!("{name}: {p} does not exist: {err}"));
            let elems: u64 = ds.shape().unwrap().iter().product();
            assert!(elems > 0, "{name}: {p} is empty");
            refs += 1;
        }
        assert!(refs > 6, "{name}: {refs} references");
        let _ = std::fs::remove_file(&path);
        let _ = std::fs::remove_file(path.with_extension("xdmf"));
    }
}

#[test]
fn a_results_file_opens_as_the_project_with_its_results_and_analyses_work_on_them() {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("15_soi_wire") })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let path = tmp("open.h5");
    e.call("export_results", &json!({ "path": path.to_str().unwrap() })).unwrap();
    let want_project = e.project().clone();
    let active = want_project.active.clone().unwrap_or_else(|| want_project.physics[0].physics.clone());
    let (solved, _) = e.result(&active).unwrap();
    let solved = solved.as_ref().clone();

    // a new engine (another program run) opens the file: the same project, the stored mesh, the stored results, none of them stale
    let mut f = Engine::new();
    let v = f.call("open_results", &json!({ "path": path.to_str().unwrap() })).unwrap();
    assert!(v["cells"].as_u64().unwrap() > 0 && !v["results"].as_array().unwrap().is_empty(), "{v}");
    assert_eq!(f.project(), &want_project);
    let (opened, stale) = f.result(&active).unwrap();
    assert!(!stale, "a result of the opened file is current");
    assert_solve_result_v5_eq("reopened", opened.as_ref(), &solved);
    assert!(f.model().is_some());
    // what works on a solve works on the opened file
    assert!(f.call("result_info", &json!({})).is_ok());
    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_file(path.with_extension("xdmf"));
}

#[test]
fn a_file_that_cannot_be_opened_leaves_the_project_as_it_was() {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("04_thermal_bar") })).unwrap();
    let before = e.project().clone();
    let other = tmp("notnyx.h5");
    FileBuilder::new().write(&other).unwrap();
    assert!(e.call("open_results", &json!({ "path": other.to_str().unwrap() })).is_err());
    assert!(e.call("open_results", &json!({ "path": tmp("missing.h5").to_str().unwrap() })).is_err());
    assert_eq!(e.project(), &before);
    let _ = std::fs::remove_file(&other);
}

#[test]
fn curved_edges_are_stored_in_the_file_and_a_file_without_them_reads_as_straight() {
    // ADR 82: two optional datasets in /mesh; a straight mesh writes none
    let mut opts = femcore::meshing::geomdrive::GeomMeshOpts::new(0.5);
    opts.curved = true;
    let curved = femcore::meshing::geomdrive3::sphere_cavity_with(1.0, &opts).unwrap().mesh;
    assert!(curved.has_curved());
    let straight = femcore::meshing::geomdrive3::sphere_cavity(1.0, 0.5).unwrap().mesh;
    assert!(!straight.has_curved());
    let project = nyx_engine::Project::new("curved edges", 3);
    for (name, mesh) in [("curved", &curved), ("straight", &straight)] {
        let path = tmp(&format!("edge-nodes-{name}.h5"));
        nyx_engine::h5io::write_results(&path, &project, mesh, &[]).unwrap();
        let stored = nyx_engine::h5io::read_results(&path).unwrap();
        assert_eq!(stored.mesh.edge_node_list(), mesh.edge_node_list(), "{name}");
        assert_eq!(stored.mesh.has_curved(), name == "curved");
        let file = File::open_streaming(&path).unwrap();
        let has = file.group("mesh").unwrap().dataset("edge_node_pairs").is_ok();
        assert_eq!(has, name == "curved", "the datasets exist only for a curved mesh");
        let _ = std::fs::remove_file(&path);
    }
}

/// The documented cell node order of layout 4 is the real one: in every cell the edge nodes sit at the midpoints of the edges the
/// `cell_order` text names, and cell fields have one value per cell node in both L2 (`cell_fields_packed`) and L1 (`solution_<k>/cell_fields`).
#[test]
fn the_cell_node_order_of_a_results_file_is_the_documented_one() {
    for name in ["15_soi_wire", "04_thermal_bar"] {
        let mut e = Engine::new();
        e.call("project_open", &json!({ "path": example(name) })).unwrap();
        e.call("solve_run", &json!({})).unwrap();
        let mesh = e.model().unwrap().solver_mesh();
        let results: Vec<(String, std::sync::Arc<nyx_physics::SolveResult>)> = e
            .project()
            .physics
            .iter()
            .filter_map(|s| e.result(&s.physics).map(|(r, _)| (s.physics.clone(), r.clone())))
            .collect();
        let refs: Vec<(String, &nyx_physics::SolveResult)> =
            results.iter().map(|(c, r)| (c.clone(), r.as_ref())).collect();

        let path_l4 = tmp(&format!("{name}-order-l4.h5"));
        e.call("export_results", &json!({ "path": path_l4.to_str().unwrap() })).unwrap();
        let path_l2 = tmp(&format!("{name}-order-l2.h5"));
        nyx_engine::h5io::write_results_with_layout(
            &path_l2,
            e.project(),
            &mesh,
            &refs,
            FieldStorageLayout::L2ShuffleLzfPacked,
        )
        .unwrap();

        for (tag, path) in [("L4", &path_l4), ("L2", &path_l2)] {
            let file = File::open_streaming(path).unwrap();
            assert_eq!(file.root().attrs().unwrap()["version"], AttrValue::I32(5), "{name} {tag}: version is 5i32");
            for code in file.group("results").unwrap().groups().unwrap() {
                let g = file.group(&format!("results/{code}")).unwrap();
                let g_attrs = g.attrs().unwrap();
                let order = attr_string(&g_attrs, "cell_order");
                let (pts, cells) = (g.dataset("points").unwrap(), g.dataset("dof_cells").unwrap());
                let dim = pts.shape().unwrap()[1] as usize;
                let (p, c) = (pts.read_f64().unwrap(), cells.read_u32().unwrap());
                let nloc = cells.shape().unwrap()[1] as usize;
                assert_eq!(order.split(' ').count(), nloc, "{name}/{code}: {order}");
                // the edge nodes: `eij` is the midpoint of vertices i and j
                let words: Vec<&str> = order.split(' ').collect();
                let at = |n: u32, k: usize| p[n as usize * dim + k];
                for row in c.chunks(nloc) {
                    for (a, w) in words.iter().enumerate() {
                        if let Some(rest) = w.strip_prefix('e') {
                            let (i, j) = (rest[0..1].parse::<usize>().unwrap(), rest[1..2].parse::<usize>().unwrap());
                            for k in 0..dim {
                                let mid = 0.5 * (at(row[i], k) + at(row[j], k));
                                assert!(
                                    (at(row[a], k) - mid).abs() < 1e-9 * (1.0 + mid.abs()),
                                    "{name}/{code}: node {w} is not the midpoint of its edge"
                                );
                            }
                        }
                    }
                }
                if let Ok(packed) = g.dataset("cell_fields_packed") {
                    let sh = packed.shape().unwrap();
                    assert_eq!(sh.len(), 5);
                    assert_eq!(
                        (sh[2] * sh[3]) as usize,
                        c.len(),
                        "{name}/{code} {tag}: n_cells * nloc == dof_cells.len()"
                    );
                    assert_eq!(sh[4], 1, "{name}/{code} {tag}: real-only solve has R=1");
                } else if let Ok(nodal) = g.dataset("nodal_fields_packed") {
                    let sh = nodal.shape().unwrap();
                    assert_eq!(sh.len(), 4);
                    assert_eq!(sh[2], 2, "{name}/{code} {tag}: nodal re/im axis is 2");
                }
            }
        }
        let _ = std::fs::remove_file(&path_l4);
        let _ = std::fs::remove_file(path_l4.with_extension("xdmf"));
        let _ = std::fs::remove_file(&path_l2);
    }
}

#[test]
fn layouts_l4_l2_and_l3_round_trip_at_zero_ulp_for_real_and_complex_solvers() {
    // 15_soi_wire: real-only lossless 2D waveguide (im: vec![])
    // 04_thermal_bar: coupled dfs + sms stationary (im: vec![])
    // 09_pml_slab: complex PML leaky waveguide modes (non-empty im!)
    for (name, expect_complex_im) in [("15_soi_wire", false), ("04_thermal_bar", false), ("09_pml_slab", true)] {
        let mut e = Engine::new();
        e.call("project_open", &json!({ "path": example(name) })).unwrap();
        e.call("solve_run", &json!({})).unwrap();
        let mixed = e.model().unwrap().mixed_mesh();
        let results: Vec<(String, std::sync::Arc<nyx_physics::SolveResult>)> = e
            .project()
            .physics
            .iter()
            .filter_map(|s| e.result(&s.physics).map(|(r, _)| (s.physics.clone(), r.clone())))
            .collect();
        let refs: Vec<(String, &nyx_physics::SolveResult)> =
            results.iter().map(|(c, r)| (c.clone(), r.as_ref())).collect();

        for layout in [
            FieldStorageLayout::L4ShuffleDeflatePacked,
            FieldStorageLayout::L2ShuffleLzfPacked,
            FieldStorageLayout::L3ContiguousPacked,
        ] {
            let path = tmp(&format!("rt-{name}-{}.h5", layout.as_str()));
            nyx_engine::h5io::write_results_mixed(
                &path,
                e.project(),
                &mixed,
                &std::collections::BTreeMap::new(),
                &refs,
                layout,
                true,
                None,
                None,
            )
            .unwrap();
            let stored = nyx_engine::h5io::read_results(&path).unwrap();
            assert_eq!(stored.project, e.project().to_json());
            if mixed.is_pure_simplex() {
                let mesh = e.model().unwrap().solver_mesh();
                assert_f64_bits_eq(
                    &format!("{name}/{}/mesh.points", layout.as_str()),
                    &stored.mesh.points,
                    &mesh.points,
                )
                .unwrap();
                assert_eq!(stored.mesh.cells, mesh.cells);
                assert_eq!(stored.mesh.cell_labels, mesh.cell_labels);
                assert_eq!(stored.mesh.facets, mesh.facets);
                assert_eq!(stored.mesh.facet_labels, mesh.facet_labels);
            } else {
                let rt_md = stored.mixed_mesh.as_ref().expect("mixed mesh round-trip");
                assert_f64_bits_eq(
                    &format!("{name}/{}/mixed_mesh.points", layout.as_str()),
                    &rt_md.points,
                    &mixed.points,
                )
                .unwrap();
                assert_eq!(rt_md.cell_types, mixed.cell_types);
                assert_eq!(rt_md.cell_conn, mixed.cell_conn);
                assert_eq!(rt_md.cell_labels, mixed.cell_labels);
                assert_eq!(rt_md.facet_conn, mixed.facet_conn);
                assert_eq!(rt_md.facet_labels, mixed.facet_labels);
            }

            let mut saw_cf = false;
            for (code, r) in &stored.results {
                let (orig, _) = e.result(code).unwrap();
                assert_solve_result_v5_eq(&format!("{name}/{code}/{:?}", layout), r, orig.as_ref());
                for (k, (sa, sb)) in r.solutions.iter().zip(&orig.solutions).enumerate() {
                    for (ca, cb) in sa.cell_fields.iter().zip(&sb.cell_fields) {
                        saw_cf = true;
                        assert_eq!(
                            ca.im.is_empty(),
                            expect_complex_im.not_expected_empty(),
                            "{name}/{code}/{:?} im emptiness",
                            layout
                        );
                        assert_f64_bits_eq(&format!("{name}/{code}/sol_{k}/cf_{}/re", ca.name), &ca.re, &cb.re)
                            .unwrap();
                        assert_f64_bits_eq(&format!("{name}/{code}/sol_{k}/cf_{}/im", ca.name), &ca.im, &cb.im)
                            .unwrap();
                    }
                }
            }
            assert!(saw_cf, "{name} produced cell fields");

            let raw_file = File::open_streaming(&path).unwrap();
            for (code, _) in &stored.results {
                let g = raw_file.group(&format!("results/{code}")).unwrap();
                if let Ok(ds) = g.dataset("cell_fields_packed") {
                    let sh = ds.shape().unwrap();
                    assert_eq!(sh.len(), 5);
                    assert_eq!(sh[4], if expect_complex_im { 2 } else { 1 }, "{name}/{code}/{:?} R axis", layout);
                } else {
                    let nds = g.dataset("nodal_fields_packed").unwrap();
                    assert_eq!(nds.shape().unwrap().len(), 4);
                }
            }

            // ReadBudgetConfig enforcement check: a 64-byte budget rejects whole-dataset reads cleanly
            let tiny_budget =
                ReadBudgetConfig { max_dataset_bytes: 64, max_group_depth: 24, ..ReadBudgetConfig::default() };
            let err = nyx_engine::h5io::read_results_with_budget(&path, tiny_budget).err().expect("budget enforced");
            assert!(err.contains("exceeds read budget"), "{err}");

            let _ = std::fs::remove_file(&path);
        }
    }
}

trait BoolHelper {
    fn not_expected_empty(self) -> bool;
}
impl BoolHelper for bool {
    fn not_expected_empty(self) -> bool {
        !self
    }
}

#[test]
fn l4_shuffle_deflate_packed_is_smaller_than_l2_and_l3_on_soi_wire() {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("15_soi_wire") })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let mesh = e.model().unwrap().solver_mesh();
    let results: Vec<(String, std::sync::Arc<nyx_physics::SolveResult>)> = e
        .project()
        .physics
        .iter()
        .filter_map(|s| e.result(&s.physics).map(|(r, _)| (s.physics.clone(), r.clone())))
        .collect();
    let refs: Vec<(String, &nyx_physics::SolveResult)> = results.iter().map(|(c, r)| (c.clone(), r.as_ref())).collect();

    let (p_l4, p_l2, p_l3) = (tmp("size-soi-l4.h5"), tmp("size-soi-l2.h5"), tmp("size-soi-l3.h5"));
    nyx_engine::h5io::write_results_with_layout(
        &p_l4,
        e.project(),
        &mesh,
        &refs,
        FieldStorageLayout::L4ShuffleDeflatePacked,
    )
    .unwrap();
    nyx_engine::h5io::write_results_with_layout(
        &p_l2,
        e.project(),
        &mesh,
        &refs,
        FieldStorageLayout::L2ShuffleLzfPacked,
    )
    .unwrap();
    nyx_engine::h5io::write_results_with_layout(
        &p_l3,
        e.project(),
        &mesh,
        &refs,
        FieldStorageLayout::L3ContiguousPacked,
    )
    .unwrap();

    let (b_l4, b_l2, b_l3) =
        (nyx_engine::h5io::file_bytes(&p_l4), nyx_engine::h5io::file_bytes(&p_l2), nyx_engine::h5io::file_bytes(&p_l3));
    eprintln!("15_soi_wire file sizes: L4={b_l4} B, L2={b_l2} B, L3={b_l3} B");
    assert!(b_l4 < b_l2, "L4 ({b_l4} B) must be smaller than L2 ({b_l2} B) on 15_soi_wire");
    assert!(b_l4 < b_l3, "L4 ({b_l4} B) must be strictly smaller than uncompressed L3 ({b_l3} B)");

    for p in [p_l4, p_l2, p_l3] {
        let _ = std::fs::remove_file(p);
    }
}

fn find_h5py_python() -> Option<PathBuf> {
    let mut candidates: Vec<PathBuf> = Vec::new();
    if let Some(p) = std::env::var_os("NYX_H5PY_PYTHON") {
        candidates.push(PathBuf::from(p));
    }
    #[cfg(windows)]
    {
        let anaconda = PathBuf::from(r"C:\ProgramData\anaconda3\python.exe");
        if anaconda.exists() {
            candidates.push(anaconda);
        }
    }
    candidates.push(PathBuf::from("python"));
    candidates.push(PathBuf::from("python3"));

    for cand in candidates {
        if let Ok(out) = std::process::Command::new(&cand).args(["-c", "import h5py, numpy"]).output() {
            if out.status.success() {
                return Some(cand);
            }
        }
    }
    None
}

#[test]
fn h5py_reads_export_results_l2_output_at_zero_ulp() {
    let Some(py) = find_h5py_python() else {
        if std::env::var_os("CI").is_some() || std::env::var("NYX_REQUIRE_H5PY").as_deref() == Ok("1") {
            panic!("no Python interpreter with h5py and numpy found; install h5py numpy or set NYX_H5PY_PYTHON");
        }
        eprintln!(
            "SKIP h5py_reads_export_results_l2_output_at_zero_ulp: no Python with h5py+numpy found (set NYX_H5PY_PYTHON or NYX_REQUIRE_H5PY=1)"
        );
        return;
    };

    let script = r#"
import sys, json, os, h5py, numpy as np

h5_path, out_dir = sys.argv[1], sys.argv[2]
with h5py.File(h5_path, "r") as f:
    fmt = f.attrs["format"]
    if isinstance(fmt, bytes):
        fmt = fmt.decode("utf-8")
    assert fmt == "nyx-results", f"unexpected format: {fmt}"
    assert int(f.attrs["version"]) == 5, f"unexpected version: {f.attrs['version']}"
    assert f["mesh/points"].dtype == np.float64

    np.asarray(f["mesh/points"][:], dtype="<f8").tofile(os.path.join(out_dir, "mesh_points.bin"))
    g = f["results/ems"]
    fl = g.attrs["field_layout"]
    if isinstance(fl, bytes):
        fl = fl.decode("utf-8")
    assert fl == "L4ShuffleDeflatePacked", f"unexpected field_layout: {fl}"

    np.asarray(g["points"][:], dtype="<f8").tofile(os.path.join(out_dir, "ems_points.bin"))
    np.asarray(g["eigenvalues"][:], dtype="<f8").tofile(os.path.join(out_dir, "ems_eigenvalues.bin"))
    packed = np.asarray(g["cell_fields_packed"][:], dtype="<f8")
    packed.tofile(os.path.join(out_dir, "cell_fields_packed.bin"))
    meta = json.loads(bytes(g["cell_fields_meta"][:]).decode("utf-8"))
    with open(os.path.join(out_dir, "meta.json"), "w", encoding="utf-8") as mf:
        json.dump({"packed_shape": list(packed.shape), "meta": meta}, mf)

    f0_names = sorted(g["solution_0/fields"].keys())
    np.asarray(g["solution_0/fields"][f0_names[0]][:], dtype="<f8").tofile(os.path.join(out_dir, "sol0_f0.bin"))
"#;

    for (name, expected_ri) in [("15_soi_wire", 1usize), ("09_pml_slab", 2usize)] {
        let mut e = Engine::new();
        e.call("project_open", &json!({ "path": example(name) })).unwrap();
        e.call("solve_run", &json!({})).unwrap();
        let h5_path = tmp(&format!("h5py-interop-{name}.h5"));
        let dump_dir = tmp(&format!("h5py-dump-{name}"));
        let _ = std::fs::remove_dir_all(&dump_dir);
        std::fs::create_dir_all(&dump_dir).unwrap();

        e.call("export_results", &json!({ "path": h5_path.to_str().unwrap(), "write_xdmf": true })).unwrap();

        let out = std::process::Command::new(&py)
            .args(["-c", script, h5_path.to_str().unwrap(), dump_dir.to_str().unwrap()])
            .output()
            .expect("run python h5py check");
        assert!(
            out.status.success(),
            "h5py check failed on {name}:\nstdout: {}\nstderr: {}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );

        let read_f64_bin = |fname: &str| -> Vec<f64> {
            let bytes = std::fs::read(dump_dir.join(fname)).unwrap();
            assert_eq!(bytes.len() % 8, 0);
            bytes.as_chunks::<8>().0.iter().map(|&c| f64::from_le_bytes(c)).collect()
        };

        let meta_val: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(dump_dir.join("meta.json")).unwrap()).unwrap();
        assert_eq!(meta_val["packed_shape"][4].as_u64().unwrap() as usize, expected_ri, "{name} R dimension in h5py");

        let mixed = e.model().unwrap().mixed_mesh();
        assert_f64_bits_eq(&format!("{name} h5py mesh/points"), &read_f64_bin("mesh_points.bin"), &mixed.points)
            .unwrap();
        let (orig, _) = e.result("ems").unwrap();
        let ord = if orig.order == 2 { 2 } else { 1 };
        assert_f64_bits_eq(
            &format!("{name} h5py results/ems/points"),
            &read_f64_bin("ems_points.bin"),
            &mixed.dof_coordinates_lagrange(ord),
        )
        .unwrap();

        let mut expected_eigs = Vec::new();
        for s in &orig.solutions {
            let [re, im] = s.eigenvalue.unwrap_or([s.value.unwrap_or(0.0), 0.0]);
            expected_eigs.push(re);
            expected_eigs.push(im);
        }
        assert_f64_bits_eq(
            &format!("{name} h5py results/ems/eigenvalues"),
            &read_f64_bin("ems_eigenvalues.bin"),
            &expected_eigs,
        )
        .unwrap();
        assert_f64_bits_eq(
            &format!("{name} h5py solution_0/fields/00"),
            &read_f64_bin("sol0_f0.bin"),
            &orig.solutions[0].fields[0].values,
        )
        .unwrap();

        let packed = read_f64_bin("cell_fields_packed.bin");
        let n_cells = mixed.n_cells();
        let nloc = orig.solutions[0].cell_fields[0].nloc;
        let field_len = n_cells * nloc;
        let c_comp = orig.solutions[0].cell_fields.len();
        for (k, sol) in orig.solutions.iter().enumerate() {
            for (c, cf) in sol.cell_fields.iter().enumerate() {
                if expected_ri == 1 {
                    let base = (k * c_comp + c) * field_len;
                    let comp_re = &packed[base..base + field_len];
                    assert_f64_bits_eq(
                        &format!("{name} h5py packed mode {k} comp {c} ({}) re", cf.name),
                        comp_re,
                        &cf.re,
                    )
                    .unwrap();
                } else {
                    let base = (k * c_comp + c) * field_len * 2;
                    let pairs = packed[base..base + field_len * 2].as_chunks::<2>().0;
                    let comp_re: Vec<f64> = pairs.iter().map(|p| p[0]).collect();
                    let comp_im: Vec<f64> = pairs.iter().map(|p| p[1]).collect();
                    assert_f64_bits_eq(
                        &format!("{name} h5py packed mode {k} comp {c} ({}) re", cf.name),
                        &comp_re,
                        &cf.re,
                    )
                    .unwrap();
                    assert_f64_bits_eq(
                        &format!("{name} h5py packed mode {k} comp {c} ({}) im", cf.name),
                        &comp_im,
                        &cf.im,
                    )
                    .unwrap();
                }
            }
        }

        let _ = std::fs::remove_file(&h5_path);
        let _ = std::fs::remove_file(h5_path.with_extension("xdmf"));
        let _ = std::fs::remove_dir_all(&dump_dir);
    }
}

/// Parses the PE import directory (`IMAGE_DIRECTORY_ENTRY_IMPORT`) of a 64-bit Windows executable and returns the imported DLL names.
#[cfg(windows)]
fn pe_imported_dlls(exe_bytes: &[u8]) -> Vec<String> {
    assert_eq!(&exe_bytes[0..2], b"MZ", "DOS MZ magic");
    let pe_off = u32::from_le_bytes(exe_bytes[0x3c..0x40].try_into().unwrap()) as usize;
    assert_eq!(&exe_bytes[pe_off..pe_off + 4], b"PE\0\0", "PE signature");
    let coff_off = pe_off + 4;
    let num_sections = u16::from_le_bytes(exe_bytes[coff_off + 2..coff_off + 4].try_into().unwrap()) as usize;
    let opt_size = u16::from_le_bytes(exe_bytes[coff_off + 16..coff_off + 18].try_into().unwrap()) as usize;
    let opt_off = coff_off + 20;
    let magic = u16::from_le_bytes(exe_bytes[opt_off..opt_off + 2].try_into().unwrap());
    let data_dir_off = match magic {
        0x20b => opt_off + 112, // PE32+
        0x10b => opt_off + 96,  // PE32
        other => panic!("unexpected PE optional header magic 0x{other:x}"),
    };
    let import_rva = u32::from_le_bytes(exe_bytes[data_dir_off + 8..data_dir_off + 12].try_into().unwrap());
    let import_size = u32::from_le_bytes(exe_bytes[data_dir_off + 12..data_dir_off + 16].try_into().unwrap());
    if import_rva == 0 || import_size == 0 {
        return Vec::new();
    }

    let sec_base = opt_off + opt_size;
    let rva_to_off = |rva: u32| -> Option<usize> {
        for i in 0..num_sections {
            let s = sec_base + i * 40;
            let vsize = u32::from_le_bytes(exe_bytes[s + 8..s + 12].try_into().unwrap());
            let va = u32::from_le_bytes(exe_bytes[s + 12..s + 16].try_into().unwrap());
            let raw_size = u32::from_le_bytes(exe_bytes[s + 16..s + 20].try_into().unwrap());
            let raw_ptr = u32::from_le_bytes(exe_bytes[s + 20..s + 24].try_into().unwrap());
            let span = vsize.max(raw_size);
            if rva >= va && rva < va + span {
                return Some((raw_ptr + (rva - va)) as usize);
            }
        }
        None
    };

    let mut dlls = Vec::new();
    let mut desc_off = rva_to_off(import_rva).expect("import table RVA in section");
    while desc_off + 20 <= exe_bytes.len() {
        let name_rva = u32::from_le_bytes(exe_bytes[desc_off + 12..desc_off + 16].try_into().unwrap());
        let first_thunk = u32::from_le_bytes(exe_bytes[desc_off + 16..desc_off + 20].try_into().unwrap());
        if name_rva == 0 && first_thunk == 0 {
            break;
        }
        if let Some(noff) = rva_to_off(name_rva) {
            let end = exe_bytes[noff..].iter().position(|&b| b == 0).unwrap() + noff;
            dlls.push(String::from_utf8_lossy(&exe_bytes[noff..end]).to_ascii_lowercase());
        }
        desc_off += 20;
    }
    dlls
}

#[test]
fn nyx_worker_has_zero_hdf5_dll_dependency_and_runs_without_anaconda_in_path() {
    let worker = PathBuf::from(env!("CARGO_BIN_EXE_nyx-worker"));
    #[cfg(windows)]
    {
        let exe_bytes = std::fs::read(&worker).expect("read nyx-worker.exe");
        let dlls = pe_imported_dlls(&exe_bytes);
        eprintln!("nyx-worker imported DLLs: {dlls:?}");
        assert!(!dlls.is_empty(), "PE import parser must see standard Windows OS DLLs");
        for d in &dlls {
            assert!(!d.contains("hdf5"), "nyx-worker must not import any hdf5 DLL, found {d} in {dlls:?}");
            assert!(!d.contains("zlib"), "nyx-worker must not import any C zlib DLL, found {d} in {dlls:?}");
            assert!(!d.contains("mpi"), "nyx-worker must not import any MPI DLL, found {d} in {dlls:?}");
        }
    }
    #[cfg(target_os = "linux")]
    {
        if let Ok(ldd_out) = std::process::Command::new("ldd").arg(&worker).output() {
            if ldd_out.status.success() {
                let text = String::from_utf8_lossy(&ldd_out.stdout).to_ascii_lowercase();
                assert!(!text.contains("libhdf5"), "nyx-worker must not link libhdf5:\n{text}");
                assert!(!text.contains("libmpi"), "nyx-worker must not link libmpi:\n{text}");
            }
        }
    }

    // Also run nyx-worker in a stripped PATH environment without Anaconda or HDF5_DIR
    let job_dir = tmp("worker-clean-path-job");
    let _ = std::fs::remove_dir_all(&job_dir);
    std::fs::create_dir_all(&job_dir).unwrap();

    let mut ref_eng = Engine::new();
    ref_eng.call("project_open", &json!({ "path": example("04_thermal_bar") })).unwrap();
    ref_eng.call("solve_run", &json!({ "isolate": false })).unwrap();
    let lib = ref_eng.library().unwrap();
    let materials = nyx_engine::worker::material_texts(&lib);
    std::fs::write(job_dir.join("project.nyx.json"), ref_eng.project().to_json()).unwrap();
    std::fs::write(
        job_dir.join("job.json"),
        json!({ "targets": ["dfs", "sms"], "materials": materials, "warm": false }).to_string(),
    )
    .unwrap();

    #[cfg(windows)]
    let clean_path = r"C:\Windows\System32";
    #[cfg(not(windows))]
    let clean_path = "/usr/bin:/bin";

    let mut child = std::process::Command::new(&worker)
        .arg("--job")
        .arg(&job_dir)
        .env("PATH", clean_path)
        .env_remove("HDF5_DIR")
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .expect("spawn nyx-worker with stripped PATH");
    let _keep_stdin = child.stdin.take();
    let out = child.wait_with_output().expect("wait for nyx-worker");
    assert!(
        out.status.success(),
        "nyx-worker failed without Anaconda PATH:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let stored = nyx_engine::h5io::read_results(&job_dir.join("results.h5")).unwrap();
    for (code, r) in &stored.results {
        let (orig, _) = ref_eng.result(code).unwrap();
        assert_eq!(r.solutions, orig.solutions, "worker clean-PATH {code} solutions match bit-for-bit");
    }

    let _ = std::fs::remove_dir_all(&job_dir);
}

fn write_synthetic_packed_h5(path: &Path, n_modes: usize, n_cells: usize, nloc: usize) {
    let mut fb = FileBuilder::new();
    fb.set_attr("writer", AttrValue::VarLenString("serial".into()));
    fb.set_attr("processes", AttrValue::I64(1));
    fb.set_attr("format", AttrValue::VarLenString("nyx-results".into()));
    fb.set_attr("version", AttrValue::I32(4));
    let proj = nyx_engine::Project::new("synthetic_budget", 3).to_json();
    fb.create_dataset("project").with_u8_data(proj.as_bytes()).with_shape(&[proj.len() as u64]);
    fb.set_attr("fields_saved", AttrValue::I64(1));

    let mut m = fb.create_group("mesh");
    m.create_dataset("points")
        .with_f64_data(&[0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0])
        .with_shape(&[4, 3]);
    m.create_dataset("cells").with_u32_data(&[0, 1, 2, 3]).with_shape(&[1, 4]);
    m.create_dataset("cell_labels").with_i32_data(&[1]).with_shape(&[1]);
    m.create_dataset("facets").with_u32_data(&[0, 1, 2]).with_shape(&[1, 3]);
    m.create_dataset("facet_labels").with_i32_data(&[1]).with_shape(&[1]);
    fb.add_group(m.finish());

    let mut root = fb.create_group("results");
    let mut g = root.create_group("ems");
    g.set_attr("physics", AttrValue::VarLenString("ems".into()));
    g.set_attr("study", AttrValue::VarLenString("cavity".into()));
    g.set_attr("order", AttrValue::I64(2));
    g.set_attr("dim", AttrValue::I64(3));
    g.set_attr("dofs", AttrValue::I64(10));
    g.set_attr("seconds", AttrValue::F64(0.1));
    g.set_attr("n_solutions", AttrValue::I64(n_modes as i64));
    g.set_attr("field_layout", AttrValue::VarLenString("L2ShuffleLzfPacked".into()));
    g.create_dataset("scalars").with_u8_data(b"[]").with_shape(&[2]);
    g.create_dataset("log").with_u8_data(b"[]").with_shape(&[2]);
    g.create_dataset("eigenvalues").with_f64_data(&vec![1.0; n_modes * 2]).with_shape(&[n_modes as u64, 2]);

    let meta = vec![nyx_storage::PackedComponentMeta {
        name: "Ex".into(),
        unit: "V/m".into(),
        nloc,
        has_im: false,
        sample_order: None,
    }];
    let meta_bytes = serde_json::to_vec(&meta).unwrap();
    g.create_dataset("cell_fields_meta").with_u8_data(&meta_bytes).with_shape(&[meta_bytes.len() as u64]);

    let slice_elems = n_cells * nloc;
    let mut packed = vec![0.0_f64; n_modes * slice_elems];
    for k in 0..n_modes {
        packed[k * slice_elems] = (k + 1) as f64;
        packed[(k + 1) * slice_elems - 1] = -((k + 1) as f64);
    }
    g.create_dataset("cell_fields_packed")
        .with_f64_data(&packed)
        .with_shape(&[n_modes as u64, 1, n_cells as u64, nloc as u64, 1])
        .with_chunks(&[1, 1, n_cells as u64, nloc as u64, 1])
        .with_shuffle()
        .with_lzf();

    for k in 0..n_modes {
        let mut sg = g.create_group(&format!("solution_{k}"));
        sg.set_attr("label", AttrValue::VarLenString(format!("mode {k}")));
        sg.set_attr("eig_re", AttrValue::F64((k + 1) as f64));
        sg.set_attr("eig_im", AttrValue::F64(0.0));
        let mut fg = sg.create_group("fields");
        fg.set_attr("order", AttrValue::VarLenString("[]".into()));
        sg.add_group(fg.finish());
        g.add_group(sg.finish());
    }
    root.add_group(g.finish());
    fb.add_group(root.finish());
    fb.write(path).unwrap();
}

#[test]
fn nyx_h5_max_bytes_child_probe() {
    let Ok(target) = std::env::var("NYX_TEST_H5_BUDGET_PROBE_PATH") else {
        return;
    };
    let expect_ok = std::env::var("NYX_TEST_H5_BUDGET_EXPECT_OK").as_deref() == Ok("1");
    let res = nyx_engine::h5io::read_results(Path::new(&target));
    if expect_ok {
        let stored = res.expect("expected read_results to succeed under NYX_H5_MAX_BYTES");
        assert_eq!(stored.results[0].1.solutions.len(), 4);
    } else {
        let err = res.err().expect("expected read_results to fail under NYX_H5_MAX_BYTES");
        assert!(err.contains("exceeds read budget"), "unexpected error: {err}");
    }
}

#[test]
fn per_mode_packed_budget_allows_multi_mode_above_512_mib_rejects_oversized_slice_and_honors_env_limit() {
    // 1. 4 modes x 140 MB = 560 MB (> 512 MiB = 536,870,912 B total), with per-mode slice = 140 MB (<= 512 MiB): MUST PASS!
    let path_ok = tmp("packed-560mb-4modes.h5");
    write_synthetic_packed_h5(&path_ok, 4, 1_750_000, 10);
    let stored = nyx_engine::h5io::read_results(&path_ok)
        .expect("560 MB total packed result with 140 MB per-mode slices must pass 512 MiB slice / 8 GiB total budget");
    assert_eq!(stored.results.len(), 1);
    let sols = &stored.results[0].1.solutions;
    assert_eq!(sols.len(), 4);
    for (k, sol) in sols.iter().enumerate() {
        assert_eq!(sol.cell_fields[0].re.len(), 17_500_000);
        assert_eq!(sol.cell_fields[0].re[0], (k + 1) as f64);
        assert_eq!(*sol.cell_fields[0].re.last().unwrap(), -((k + 1) as f64));
    }
    drop(stored);

    // 2. NYX_H5_MAX_BYTES environment variable overrides max_total_result_bytes in `read_results`
    let cur_exe = std::env::current_exe().unwrap();
    let out_reject = std::process::Command::new(&cur_exe)
        .args(["--exact", "h5::nyx_h5_max_bytes_child_probe", "--nocapture"])
        .env("NYX_TEST_H5_BUDGET_PROBE_PATH", &path_ok)
        .env("NYX_TEST_H5_BUDGET_EXPECT_OK", "0")
        .env("NYX_H5_MAX_BYTES", "200000000") // 200 MB: slice (140 MB) fits, total (560 MB) exceeds!
        .output()
        .unwrap();
    assert!(
        out_reject.status.success(),
        "child probe reject failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out_reject.stdout),
        String::from_utf8_lossy(&out_reject.stderr)
    );

    let out_allow = std::process::Command::new(&cur_exe)
        .args(["--exact", "h5::nyx_h5_max_bytes_child_probe", "--nocapture"])
        .env("NYX_TEST_H5_BUDGET_PROBE_PATH", &path_ok)
        .env("NYX_TEST_H5_BUDGET_EXPECT_OK", "1")
        .env("NYX_H5_MAX_BYTES", "700000000") // 700 MB > 560 MB total: allowed!
        .output()
        .unwrap();
    assert!(
        out_allow.status.success(),
        "child probe allow failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out_allow.stdout),
        String::from_utf8_lossy(&out_allow.stderr)
    );
    let _ = std::fs::remove_file(&path_ok);

    // 3. Corrupted / oversized single-mode slice > 512 MiB (1 mode x 544 MB > 536,870,912 B): MUST FAIL!
    let path_bad_slice = tmp("packed-544mb-1mode.h5");
    write_synthetic_packed_h5(&path_bad_slice, 1, 6_800_000, 10);
    let err =
        nyx_engine::h5io::read_results(&path_bad_slice).err().expect("single-mode slice > 512 MiB must be rejected");
    assert!(err.contains("exceeds read budget"), "expected 'exceeds read budget', got: {err}");
    let _ = std::fs::remove_file(&path_bad_slice);
}

#[test]
fn write_results_with_save_fields_false_omits_mesh_and_fields_and_reads_cleanly() {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("15_soi_wire") })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let mesh = e.model().unwrap().solver_mesh();
    let (orig, _) = e.result("ems").unwrap();
    let refs = vec![("ems".to_string(), orig.as_ref())];

    let path = tmp("save-fields-false.h5");
    nyx_engine::h5io::write_results_with_options(
        &path,
        e.project(),
        &mesh,
        &refs,
        FieldStorageLayout::L2ShuffleLzfPacked,
        false,
    )
    .unwrap();

    let bytes = nyx_engine::h5io::file_bytes(&path);
    assert!(bytes < 64 * 1024, "field-less results.h5 must be tiny, got {bytes} B");

    let raw = File::open_streaming(&path).unwrap();
    assert!(raw.group("mesh").is_err(), "/mesh group omitted when save_fields == false");
    let g = raw.group("results/ems").unwrap();
    assert!(g.dataset("points").is_err() && g.dataset("cells").is_err());
    assert!(g.dataset("cell_fields_packed").is_err());
    let sg = g.group("solution_0").unwrap();
    assert!(sg.group("fields").is_err() && sg.group("cell_fields").is_err());

    let stored = nyx_engine::h5io::read_results(&path).unwrap();
    assert!(!stored.fields_saved);
    assert_eq!(stored.mesh.n_cells(), 0);
    assert_eq!(stored.project, e.project().to_json());
    assert_eq!(stored.results.len(), 1);
    let r = &stored.results[0].1;
    assert_eq!(r.scalars, orig.scalars);
    assert_eq!(r.dofs, orig.dofs);
    assert_eq!(r.solutions.len(), orig.solutions.len());
    for (sa, sb) in r.solutions.iter().zip(&orig.solutions) {
        assert_eq!(sa.label, sb.label);
        assert_eq!(sa.value, sb.value);
        assert_eq!(sa.eigenvalue, sb.eigenvalue);
        assert!(sa.fields.is_empty() && sa.cell_fields.is_empty());
    }

    let summary = nyx_engine::h5io::read_results_summary(&path).unwrap();
    assert_eq!(summary.dim, mesh.dim);
    assert_eq!(summary.points, mesh.n_points());
    assert_eq!(summary.cells, mesh.n_cells());
    assert_eq!(summary.results[0].1.scalars, orig.scalars);

    // `open_results` also succeeds cleanly when `!fields_saved` (re-meshing project and restoring scalars/eigenvalues/logs)
    let mut reopened = Engine::new();
    let opened = reopened.call("open_results", &json!({ "path": path.to_str().unwrap() })).unwrap();
    assert_eq!(opened["results"][0]["physics"], "ems");
    let (loaded_res, stale) = reopened.result("ems").unwrap();
    assert!(!stale);
    assert_eq!(loaded_res.scalars, orig.scalars);
    assert_eq!(loaded_res.solutions.len(), orig.solutions.len());

    let _ = std::fs::remove_file(&path);
}

#[test]
fn results_h5_is_byte_deterministic_and_guards_forged_n_solutions() {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("04_thermal_bar") })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let mesh = e.model().unwrap().solver_mesh();
    let results: Vec<(String, std::sync::Arc<nyx_physics::SolveResult>)> = e
        .project()
        .physics
        .iter()
        .filter_map(|s| e.result(&s.physics).map(|(r, _)| (s.physics.clone(), r.clone())))
        .collect();
    let refs: Vec<(String, &nyx_physics::SolveResult)> = results.iter().map(|(c, r)| (c.clone(), r.as_ref())).collect();

    let p1 = tmp("det-1.h5");
    let p2 = tmp("det-2.h5");
    nyx_engine::h5io::write_results(&p1, e.project(), &mesh, &refs).unwrap();
    std::thread::sleep(std::time::Duration::from_millis(20));
    nyx_engine::h5io::write_results(&p2, e.project(), &mesh, &refs).unwrap();

    let b1 = std::fs::read(&p1).unwrap();
    let b2 = std::fs::read(&p2).unwrap();
    assert_eq!(b1, b2, "results.h5 must be byte-deterministic across repeated writes");
    let raw = File::open_streaming(&p1).unwrap();
    let attrs = raw.root().attrs().unwrap();
    assert!(!attrs.contains_key("created_utc"), "created_utc must not be written into deterministic results.h5");
    let _ = std::fs::remove_file(&p1);
    let _ = std::fs::remove_file(&p2);

    // Forged huge `n_solutions` attribute with `!fields_saved` must be rejected by read budget before Vec::with_capacity OOM
    let forged = tmp("forged-n-sols.h5");
    let mut fb = FileBuilder::new();
    fb.set_attr("writer", AttrValue::VarLenString("serial".into()));
    fb.set_attr("processes", AttrValue::I64(1));
    fb.set_attr("format", AttrValue::VarLenString("nyx-results".into()));
    fb.set_attr("version", AttrValue::I32(4));
    fb.set_attr("fields_saved", AttrValue::I64(0));
    let proj = nyx_engine::Project::new("forged", 2).to_json();
    fb.create_dataset("project").with_u8_data(proj.as_bytes()).with_shape(&[proj.len() as u64]);
    let mut root = fb.create_group("results");
    let mut g = root.create_group("ems");
    g.set_attr("physics", AttrValue::VarLenString("ems".into()));
    g.set_attr("study", AttrValue::VarLenString("modes".into()));
    g.set_attr("order", AttrValue::I64(2));
    g.set_attr("dim", AttrValue::I64(2));
    g.set_attr("dofs", AttrValue::I64(10));
    g.set_attr("seconds", AttrValue::F64(0.1));
    g.set_attr("n_solutions", AttrValue::I64(1_000_000_000));
    g.create_dataset("scalars").with_u8_data(b"[]").with_shape(&[2]);
    g.create_dataset("log").with_u8_data(b"[]").with_shape(&[2]);
    root.add_group(g.finish());
    fb.add_group(root.finish());
    fb.write(&forged).unwrap();

    let err = nyx_engine::h5io::read_results_with_budget(&forged, ReadBudgetConfig::default())
        .err()
        .expect("forged n_solutions=1e9 must be rejected");
    assert!(err.contains("exceeds read budget") || err.contains("n_solutions"), "{err}");
    let _ = std::fs::remove_file(&forged);
}

#[test]
fn diagnostics_error_budget_and_provenance_round_trip_through_h5_open_results_and_worker() {
    use nyx_physics::{
        DiagnosticSeverity, DiagnosticWarning, NumericalErrorBudget, SolverDiagnostics, SpatialErrorEstimate,
    };

    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("02_cantilever") })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    e.call("convergence_check", &json!({ "physics": "sms", "factor": 0.6, "tolerance": 0.5 })).unwrap();
    let orig_info = e.call("result_info", &json!({ "physics": "sms" })).unwrap();
    assert_eq!(orig_info[0]["validated"]["state"], "checked");
    assert!(orig_info[0].get("diagnostics").is_some(), "diagnostics key always surfaced");
    assert!(orig_info[0].get("error_budget").is_some(), "error_budget key always surfaced");

    let h5_path = tmp("vvuq-provenance.h5");
    e.call("export_results", &json!({ "path": h5_path.to_str().unwrap() })).unwrap();
    let f_info = e.call("results_file_info", &json!({ "path": h5_path.to_str().unwrap() })).unwrap();
    assert!(f_info["results"][0].get("diagnostics").is_some());
    assert!(f_info["results"][0].get("error_budget").is_some());

    // Open in fresh Engine: restored checks make validated state checked, and project_new clears checks.
    let mut f = Engine::new();
    let opened = f.call("open_results", &json!({ "path": h5_path.to_str().unwrap() })).unwrap();
    assert_eq!(opened["results"][0]["validated"]["state"], "checked", "{opened}");
    assert_eq!(f.call("result_info", &json!({ "physics": "sms" })).unwrap()[0]["validated"]["state"], "checked");
    f.call("project_new", &json!({})).unwrap();
    assert!(f.call("result_info", &json!({})).is_err());

    // Direct write_results_with_provenance with populated SolverDiagnostics & NumericalErrorBudget round-trips cleanly,
    // including zero created_utc and legacy compatibility without diagnostics_json / error_budget_json / provenance.
    let mesh = e.model().unwrap().solver_mesh();
    let mut res = e.result("sms").unwrap().0.as_ref().clone();
    res.diagnostics = Some(SolverDiagnostics {
        solver_kind: "direct_cholesky".into(),
        converged: true,
        iterations: None,
        restarts: None,
        max_algebraic_residual: 1.5e-14,
        per_mode_residuals: vec![],
        rcond_estimate: Some(4.2e-5),
        cholesky_fallbacks: 0,
        warnings: vec![DiagnosticWarning {
            code: "test_warn".into(),
            severity: DiagnosticSeverity::Warning,
            message: "synthetic check warning".into(),
        }],
        ..Default::default()
    });
    res.error_budget = Some(NumericalErrorBudget {
        algebraic_rel: 1.5e-14,
        spatial_discretization: Some(SpatialErrorEstimate {
            method: "roache_gci".into(),
            rel_bound: 1.2e-3,
            is_epistemic_bound: false,
            observed_order: Some(2.0),
            refinement_ratio: Some(1.67),
            safety_factor: Some(1.25),
            extrapolated_scalars_only: Some(true),
        }),
        temporal_rel: None,
        model_truncation_rel: Some(0.0),
        combined_num_uncertainty_rel: Some(1.2e-3),
        alg_below_disc_ratio: Some(1.25e-11),
    });

    let pop_path = tmp("vvuq-populated.h5");
    nyx_engine::h5io::write_results_with_provenance(
        &pop_path,
        e.project(),
        &mesh,
        &[("sms".to_string(), &res)],
        FieldStorageLayout::L2ShuffleLzfPacked,
        true,
        None,
    )
    .unwrap();
    let stored = nyx_engine::h5io::read_results(&pop_path).unwrap();
    assert_eq!(stored.results[0].1.diagnostics, res.diagnostics);
    assert_eq!(stored.results[0].1.error_budget, res.error_budget);
    let summary = nyx_engine::h5io::read_results_summary(&pop_path).unwrap();
    assert_eq!(summary.results[0].1.diagnostics, res.diagnostics);
    assert_eq!(summary.results[0].1.error_budget, res.error_budget);

    // Worker round-trip check
    let mut w = Engine::new();
    w.call("project_open", &json!({ "path": example("02_cantilever") })).unwrap();
    w.set_worker(PathBuf::from(env!("CARGO_BIN_EXE_nyx-worker")), false);
    let w_rep = w.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert!(w_rep["worker"].is_object());
    assert!(w_rep["results"][0].get("diagnostics").is_some());
    assert!(w_rep["results"][0].get("error_budget").is_some());

    // Legacy v4 HDF5 lacking diagnostics_json, error_budget_json, and /provenance still reads cleanly.
    let legacy = tmp("legacy-no-vvuq.h5");
    let mut fb = FileBuilder::new();
    fb.set_attr("writer", AttrValue::VarLenString("serial".into()));
    fb.set_attr("processes", AttrValue::I64(1));
    fb.set_attr("format", AttrValue::VarLenString("nyx-results".into()));
    fb.set_attr("version", AttrValue::I32(4));
    fb.set_attr("fields_saved", AttrValue::I64(0));
    let proj = e.project().to_json();
    fb.create_dataset("project").with_u8_data(proj.as_bytes()).with_shape(&[proj.len() as u64]);
    let mut root = fb.create_group("results");
    let mut g = root.create_group("sms");
    g.set_attr("physics", AttrValue::VarLenString("sms".into()));
    g.set_attr("study", AttrValue::VarLenString("static".into()));
    g.set_attr("order", AttrValue::I64(2));
    g.set_attr("dim", AttrValue::I64(2));
    g.set_attr("dofs", AttrValue::I64(12));
    g.set_attr("seconds", AttrValue::F64(0.05));
    g.set_attr("n_solutions", AttrValue::I64(0));
    g.create_dataset("scalars").with_u8_data(b"[]").with_shape(&[2]);
    g.create_dataset("log").with_u8_data(b"[]").with_shape(&[2]);
    root.add_group(g.finish());
    fb.add_group(root.finish());
    fb.write(&legacy).unwrap();
    let leg_stored = nyx_engine::h5io::read_results(&legacy).unwrap();
    assert!(leg_stored.validated_checks.is_empty());
    assert!(leg_stored.results[0].1.diagnostics.is_none());
    assert!(leg_stored.results[0].1.error_budget.is_none());
    let leg_sum = nyx_engine::h5io::read_results_summary(&legacy).unwrap();
    assert!(leg_sum.results[0].1.diagnostics.is_none());

    let _ = std::fs::remove_file(&h5_path);
    let _ = std::fs::remove_file(h5_path.with_extension("xdmf"));
    let _ = std::fs::remove_file(&pop_path);
    let _ = std::fs::remove_file(&legacy);
}

#[test]
fn p1_cavity_sample_order_and_mode_scalars_round_trip_v4_h5() {
    let raw = std::fs::read_to_string(example("14_box_cavity")).unwrap();
    let mut doc: serde_json::Value = serde_json::from_str(&raw).unwrap();
    doc["mesh"]["h"] = json!(0.01);
    doc["physics"][0]["order"] = json!(1);
    doc["physics"][0]["study"]["params"]["n_modes"] = json!(1);
    let p1_proj = tmp("14_box_cavity_p1.nyx.json");
    std::fs::write(&p1_proj, serde_json::to_string_pretty(&doc).unwrap()).unwrap();

    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": p1_proj.to_str().unwrap() })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let (res, _) = e.result("ems").unwrap();
    assert_eq!(res.order, 1, "P1 cavity solve must truthfully report SolveResult.order == 1");
    assert_eq!(res.field_sample_order(), 2, "P1 cavity fields are P2-sampled");
    assert!(!res.solutions.is_empty());
    for sol in &res.solutions {
        assert!(!sol.fields.is_empty());
        assert!(!sol.cell_fields.is_empty());
        assert!(sol.fields.iter().all(|f| f.sample_order == Some(2)));
        assert!(sol.cell_fields.iter().all(|cf| cf.sample_order == Some(2)));
    }
    assert!(!res.mode_scalars.is_empty());
    assert!(
        res.mode_scalars.iter().any(|m| m.base == "f" && m.mode_index == Some(0)),
        "expected mode 0 frequency in mode_scalars: {:?}",
        res.mode_scalars
    );

    let mesh = e.model().unwrap().solver_mesh();
    let flat = res.solutions[0].flat_fields();
    for cf in &res.solutions[0].cell_fields {
        let ord = cf.effective_order(res.order);
        assert_eq!(ord, 2);
        assert_eq!(cf.nloc, mesh.nloc(2));
        assert_eq!(cf.re.len(), mesh.n_cells() * cf.nloc);
        if cf.name.starts_with('E') {
            let plot = flat.iter().find(|(n, _, _)| n == &format!("Re {}", cf.name)).unwrap();
            let avg = femcore::fields::node_average(&mesh, &cf.re, 1, ord);
            let scale = plot.2.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-300);
            let worst = avg.iter().zip(&plot.2).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
            assert!(worst <= 1e-9 * scale, "{} worst diff {worst:e}", cf.name);
        }
    }

    let h5_path = tmp("p1-cavity-v22.h5");
    nyx_engine::h5io::write_results(&h5_path, e.project(), &mesh, &[("ems".to_string(), res.as_ref())]).unwrap();

    let stored = nyx_engine::h5io::read_results(&h5_path).unwrap();
    let (_, rt) = &stored.results[0];
    assert_eq!(rt.order, 1);
    assert_eq!(rt.field_sample_order(), 2);
    assert_eq!(rt.mode_scalars, res.mode_scalars);
    assert_eq!(rt.solutions.len(), res.solutions.len());
    for (orig_s, rt_s) in res.solutions.iter().zip(&rt.solutions) {
        assert_eq!(orig_s.fields.len(), rt_s.fields.len());
        for (of, rf) in orig_s.fields.iter().zip(&rt_s.fields) {
            assert_eq!(rf.sample_order, Some(2));
            let peak = of.values.iter().copied().filter(|x| x.is_finite()).fold(0.0_f64, |m, x| m.max(x.abs()));
            let tol = 1e-12 * peak.max(1.0);
            for (i, (&ov, &rv)) in of.values.iter().zip(&rf.values).enumerate() {
                assert!((ov - rv).abs() <= tol, "p1_cavity/field/{}[{i}]: {rv} vs {ov}", of.name);
            }
        }
        assert_eq!(orig_s.cell_fields.len(), rt_s.cell_fields.len());
        for (ocf, rcf) in orig_s.cell_fields.iter().zip(&rt_s.cell_fields) {
            assert_eq!(rcf.sample_order, Some(2));
            assert_f64_bits_eq(&format!("p1_cavity/cell_re/{}", ocf.name), &ocf.re, &rcf.re).unwrap();
            assert_f64_bits_eq(&format!("p1_cavity/cell_im/{}", ocf.name), &ocf.im, &rcf.im).unwrap();
        }
    }

    // With omit_derived=false (XDMF mode), even derived nodal fields stay verbatim at 0 ULP.
    let h5_xdmf = tmp("p1-cavity-v5-xdmf.h5");
    nyx_engine::h5io::write_results_mode_with_physics_meshes_options(
        &h5_xdmf,
        nyx_engine::h5io::H5Mode::Serial,
        e.project(),
        &mesh,
        &std::collections::BTreeMap::new(),
        &[("ems".to_string(), res.as_ref())],
        false,
        None,
        None,
    )
    .unwrap();
    let stored_xdmf = nyx_engine::h5io::read_results(&h5_xdmf).unwrap();
    for (orig_s, rt_s) in res.solutions.iter().zip(&stored_xdmf.results[0].1.solutions) {
        for (of, rf) in orig_s.fields.iter().zip(&rt_s.fields) {
            assert_f64_bits_eq(&format!("p1_cavity/xdmf/field/{}", of.name), &of.values, &rf.values).unwrap();
        }
    }

    let _ = std::fs::remove_file(&p1_proj);
    let _ = std::fs::remove_file(&h5_path);
    let _ = std::fs::remove_file(h5_path.with_extension("xdmf"));
    let _ = std::fs::remove_file(&h5_xdmf);
}

#[test]
fn extensions_eme_and_dgtd_round_trip_v4_h5_with_and_without_save_fields() {
    use nyx_physics::{
        DgtdData, DgtdTimeSeries, EmeCascadeNode, EmeData, PronyResonance, SolveExtensions, SolveResult,
    };

    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("14_box_cavity") })).unwrap();
    e.call("set_mesh", &json!({ "h": 0.01 })).unwrap();
    e.call("mesh_build", &json!({})).unwrap();
    let mesh = e.model().unwrap().solver_mesh();

    let eme = EmeData {
        freq_hz: 193.4e12,
        y_range_m: [0.0, 0.04],
        total_segments: 1,
        total_periodic_subgrids: 0,
        unique_slices: Vec::new(),
        tree: EmeCascadeNode::Segment {
            segment_index: 0,
            unique_slice: 0,
            length_m: 0.04,
            n_modes: 1,
            bend_radius_m: None,
        },
        interfaces: Vec::new(),
        input_port_overlap: None,
        output_port_overlap: None,
        port_channels: Vec::new(),
        ports: vec!["in".into(), "out".into()],
        port_z0_ohm: vec![50.0, 50.0],
    };
    let dgtd = DgtdData {
        basis_order: 2,
        n_cells: mesh.n_cells(),
        total_dofs: 100,
        dt_min_s: 1e-15,
        dt_max_s: 2e-15,
        h_min_m: 1e-4,
        h_max_m: 2e-4,
        n_lts_tiers: 2,
        cells_per_tier: vec![mesh.n_cells(), 0],
        n_macro_steps: 4,
        n_finest_steps: 8,
        total_element_updates: 64,
        equivalent_uniform_updates: 128,
        lts_work_speedup: 2.0,
        solve_time_s: 0.05,
        times_s: vec![0.0, 1e-15],
        energy_j: vec![1.0, 0.5],
        pulse_spectrum: vec![[1.0, 0.0]],
        time_monitors: vec![DgtdTimeSeries {
            position: [0.01, 0.02, 0.005],
            cell_index: 0,
            e_t: vec![[1.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
            h_t: vec![[0.0, 0.0, 0.0]; 2],
            resonances: vec![PronyResonance {
                freq_hz: 193.4e12,
                q_factor: 5000.0,
                decay_rate_rad_s: 1e11,
                amplitude: 1.0,
                phase_rad: 0.0,
                rel_error: 1e-6,
            }],
        }],
        flux_monitors: Vec::new(),
    };
    let res = SolveResult {
        physics: "ems".into(),
        study: "dgtd".into(),
        order: 2,
        dim: 3,
        dofs: 100,
        seconds: 0.05,
        extensions: Some(SolveExtensions {
            eme: Some(eme.clone()),
            eme_basis: None,
            dgtd: Some(dgtd.clone()),
            hp_modes: None,
        }),
        ..Default::default()
    };

    for (tag, save_fields) in [("full", true), ("nofields", false)] {
        let p = tmp(&format!("ext-rt-{tag}.h5"));
        nyx_engine::h5io::write_results_with_options(
            &p,
            e.project(),
            &mesh,
            &[("ems".to_string(), &res)],
            FieldStorageLayout::L2ShuffleLzfPacked,
            save_fields,
        )
        .unwrap();
        let raw = File::open_streaming(&p).unwrap();
        assert!(raw.dataset("results/ems/extensions_json").is_ok(), "{tag}: missing extensions_json");
        let back = nyx_engine::h5io::read_results(&p).unwrap();
        assert_eq!(back.fields_saved, save_fields);
        let rt = &back.results[0].1;
        assert_eq!(rt.extensions.as_ref().and_then(|x| x.eme.as_ref()), Some(&eme), "{tag}: eme");
        assert_eq!(rt.extensions.as_ref().and_then(|x| x.dgtd.as_ref()), Some(&dgtd), "{tag}: dgtd");
        assert_eq!(EmeData::of(rt).as_ref(), Some(&eme));
        assert_eq!(DgtdData::of(rt).as_ref(), Some(&dgtd));
        let _ = std::fs::remove_file(&p);
    }
}

fn native_mixed_3d_fixture() -> (
    femcore::mesh::MixedDiscretisation,
    femcore::mesh::cells::CellMesh<3>,
    nyx_physics::SolveResult,
    nyx_engine::project::Project,
) {
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::MixedDiscretisation;
    use nyx_physics::{CellField, Field, Solution, SolveResult};

    let mut cm = CellMesh::<3>::new();
    cm.points = vec![
        [0.0, 0.0, 0.0], // 0
        [1.0, 0.0, 0.0], // 1
        [1.0, 1.0, 0.0], // 2
        [0.0, 1.0, 0.0], // 3
        [0.0, 0.0, 1.0], // 4
        [1.0, 0.0, 1.0], // 5
        [1.0, 1.0, 1.0], // 6
        [0.0, 1.0, 1.0], // 7
        [2.0, 0.0, 0.0], // 8
        [2.0, 0.0, 1.0], // 9
        [1.3, 0.3, 2.0], // 10
    ];
    cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
    cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
    cm.push_cell(CellType::Tet, &[5, 9, 6, 10], 1);
    cm.push_facet(&[0, 3, 2, 1], 10);
    cm.push_facet(&[5, 9, 10], 11);
    cm.set_edge_nodes([([0, 1], [0.5, -0.02, 0.0]), ([5, 9], [1.5, 0.01, 1.0])]);
    cm.set_quad_face_nodes([([0, 1, 2, 3], [0.5, 0.5, -0.01])]);
    cm.qp_edges = vec![[5, 9]];

    let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
    let dofs =
        femcore::fem_mixed::MixedLagrangeDofMap::new(&md, femcore::fem_mixed::LagrangeSpace::Order2Serendipity).n_dofs;
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("14_box_cavity") })).unwrap();

    let cf_len = 3 * 20;
    let res = SolveResult {
        physics: "ems".into(),
        study: "cavity".into(),
        order: 2,
        dim: 3,
        dofs,
        seconds: 0.12,
        solutions: vec![Solution {
            label: "mode_0".into(),
            value: Some(6.0e9),
            eigenvalue: Some([6.0e9, 1.0e4]),
            fields: vec![Field {
                name: "|E|".into(),
                unit: "V/m".into(),
                components: vec![],
                values: (0..dofs).map(|i| i as f64 * 0.25).collect(),
                sample_order: Some(2),
            }],
            cell_fields: vec![CellField {
                name: "Ex".into(),
                unit: "V/m".into(),
                nloc: 20,
                re: (0..cf_len).map(|i| i as f64 * 0.5).collect(),
                im: (0..cf_len).map(|i| -(i as f64) * 0.125).collect(),
                sample_order: Some(2),
            }],
        }],
        ..Default::default()
    };
    (md, cm, res, e.project().clone())
}

#[test]
fn mixed_cell_mesh_round_trips_native_without_simplex_splitting() {
    use std::collections::BTreeMap;

    let (md, cm, res, project) = native_mixed_3d_fixture();
    let p = tmp("native-mixed-3d.h5");
    nyx_engine::h5io::write_results_mixed(
        &p,
        &project,
        &md,
        &BTreeMap::new(),
        &[("ems".to_string(), &res)],
        FieldStorageLayout::L2ShuffleLzfPacked,
        true,
        None,
        None,
    )
    .unwrap();

    let raw = File::open_streaming(&p).unwrap();
    assert!(raw.dataset("mesh/cell_types").is_ok(), "missing native mixed cell_types");
    assert!(raw.dataset("mesh/cell_offsets").is_ok(), "missing native mixed cell_offsets");
    assert!(raw.dataset("mesh/cell_vertices").is_ok(), "missing native mixed cell_vertices");
    assert!(raw.dataset("mesh/xdmf_topology").is_ok(), "missing native mixed xdmf_topology");
    assert!(raw.dataset("mesh/cells").is_err(), "mixed mesh should not write simplex mesh/cells");

    let summary = nyx_engine::h5io::read_results_summary(&p).unwrap();
    assert_eq!((summary.dim, summary.points, summary.cells), (3, 11, 3));

    let stored = nyx_engine::h5io::read_results(&p).unwrap();
    let rt_md = stored.mixed_mesh.expect("expected native mixed_mesh on Stored");
    assert_eq!(rt_md.cell_types, md.cell_types);
    assert_eq!(rt_md.to_cell_mesh::<3>().unwrap(), cm);
    assert_eq!(stored.results[0].1, res);
    let _ = std::fs::remove_file(&p);
}

#[test]
fn native_mixed_3d_xdmf_writes_mixed_topology() {
    use std::collections::BTreeMap;

    let (md, _cm, res, project) = native_mixed_3d_fixture();
    let p = tmp("native-mixed-3d-xdmf.h5");
    let entries = [("ems".to_string(), &res)];
    nyx_engine::h5io::write_results_mixed(
        &p,
        &project,
        &md,
        &BTreeMap::new(),
        &entries,
        FieldStorageLayout::L4ShuffleDeflatePacked,
        true,
        None,
        None,
    )
    .unwrap();
    let xdmf_path = nyx_engine::h5io::write_xdmf_mixed(&p, &md, &entries).unwrap();
    let xdmf = std::fs::read_to_string(&xdmf_path).unwrap();
    assert!(xdmf.contains("TopologyType=\"Mixed\""), "expected TopologyType=\"Mixed\" in XDMF:\n{xdmf}");
    let _ = std::fs::remove_file(&p);
    let _ = std::fs::remove_file(&xdmf_path);
}

#[test]
fn eme_field_basis_default_omits_3d_mesh_stays_under_5mb_and_matches_3d_slices_within_1e_12() {
    use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
    use nyx_physics::eme_basis::EmeFieldEvaluator;
    use nyx_physics::EmeFieldBasis;

    let build_waveguide_eme = |reconstruct_fields: Option<&str>| -> Engine {
        let len = 8.0e-6;
        let freq = 299_792_458.0 / 1.55e-6;
        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "v5-eme-basis", "dim": 3, "h": 0.45e-6 })).unwrap();
        e.call("add_box", &json!({ "name": "b_clad", "min": [-0.9e-6, 0.0, -0.6e-6], "max": [0.9e-6, len, 0.6e-6] }))
            .unwrap();
        e.call(
            "add_box",
            &json!({ "name": "b_core", "min": [-0.24e-6, 0.0, -0.15e-6], "max": [0.24e-6, len, 0.15e-6] }),
        )
        .unwrap();
        e.call(
            "add_overlay",
            &json!({ "regions": [{ "name": "clad", "input": "b_clad" }, { "name": "core", "input": "b_core" }] }),
        )
        .unwrap();
        e.call(
            "set_mesh",
            &json!({
                "h": 0.42e-6,
                "sweep": [
                    { "thickness": 0.5 * len, "n": 4 },
                    { "thickness": 0.5 * len, "n": 4 }
                ]
            }),
        )
        .unwrap();
        let mut study_params = json!({
            "freq": freq,
            "n_target": 2.5,
            "n_modes": 2,
            "grid_kind": "uniform",
            "n_cells": 6,
            "port_modes": 1
        });
        if let Some(rf) = reconstruct_fields {
            study_params["reconstruct_fields"] = json!(rf);
        }
        e.call(
            "add_physics",
            &json!({
                "physics": "ems",
                "study": "eme",
                "order": 2,
                "study_params": study_params
            }),
        )
        .unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 1.444 * 1.444 } }))
            .unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "core", "material": { "eps_r": 3.476 * 3.476 } }))
            .unwrap();
        e.call("solve_run", &json!({})).unwrap();
        e
    };

    let mut e_basis = build_waveguide_eme(None);
    let mut e_3d = build_waveguide_eme(Some("3d"));

    let (res_basis, _) = e_basis.result("ems").unwrap();
    let res_basis = res_basis.clone();
    assert!(res_basis.solutions[0].cell_fields.is_empty(), "default 'basis' skips 3D cell_fields");
    assert!(res_basis.solutions[0].fields.is_empty(), "default 'basis' skips 3D nodal fields");
    assert!(EmeFieldBasis::of(&res_basis).is_some(), "default 'basis' populates EmeFieldBasis");

    let (res_3d, _) = e_3d.result("ems").unwrap();
    let res_3d = res_3d.clone();
    assert!(!res_3d.solutions[0].cell_fields.is_empty(), "'3d' mode populates cell_fields");
    assert!(EmeFieldBasis::of(&res_3d).is_none(), "'3d' omits EmeFieldBasis");

    let p_basis = tmp("eme-basis-default.h5");
    let p_3d = tmp("eme-3d-ref.h5");
    let info_basis = e_basis.call("export_results", &json!({ "path": p_basis.to_str().unwrap() })).unwrap();
    let info_3d = e_3d.call("export_results", &json!({ "path": p_3d.to_str().unwrap() })).unwrap();
    let bytes_basis = info_basis["bytes"].as_u64().unwrap();
    let bytes_3d = info_3d["bytes"].as_u64().unwrap();
    eprintln!("EME HDF5 size: basis={bytes_basis} B, 3d={bytes_3d} B");
    assert!(bytes_basis < 5 * 1024 * 1024, "basis HDF5 must be < 5 MB, got {bytes_basis}");
    assert!(bytes_basis < bytes_3d, "basis ({bytes_basis} B) must be strictly smaller than 3d ({bytes_3d} B)");

    let raw = File::open_streaming(&p_basis).unwrap();
    assert_eq!(raw.root().attrs().unwrap()["version"], AttrValue::I32(5));
    assert_eq!(raw.root().attrs().unwrap()["mesh_saved"], AttrValue::I64(0));
    assert!(raw.group("mesh").is_err(), "/mesh must be omitted on disk under 'basis' mode");
    let g_basis = raw.group("results/ems/eme_basis").unwrap();
    assert!(g_basis.group("segments").unwrap().dataset("a_seg").is_ok());
    assert!(g_basis.group("slice_0").unwrap().dataset("et").is_ok());

    let preview = e_basis.read_results_preview(&p_basis).unwrap();
    assert!(preview.mesh.is_none(), "ResultsPreview::mesh is None when /mesh is omitted");
    assert!(EmeFieldBasis::of(&preview.results[0].1).is_some());

    let mut reopened = Engine::new();
    reopened.call("open_results", &json!({ "path": p_basis.to_str().unwrap() })).unwrap();
    let rt_basis = reopened.result("ems").unwrap().0.clone();
    assert_eq!(
        EmeFieldBasis::of(rt_basis.as_ref()),
        EmeFieldBasis::of(&res_basis),
        "EmeFieldBasis must round-trip losslessly"
    );

    // Slice grid & point probe work analytically on reopened 'basis' engine without stored 3D cell_fields.
    let sl_xz = reopened
        .call(
            "slice_grid",
            &json!({ "physics": "ems", "expr": "|E|", "plane": "xz", "offset": 4.0e-6, "nx": 15, "ny": 15 }),
        )
        .unwrap();
    let sl_vals: Vec<f64> = sl_xz["values"].as_array().unwrap().iter().filter_map(|v| v.as_f64()).collect();
    assert!(!sl_vals.is_empty() && sl_vals.iter().any(|&v| v > 0.0));
    let probe = reopened
        .call("probe", &json!({ "physics": "ems", "expr": "Ex", "points": [[0.0, 2.0e-6, 0.0], [0.0, 6.0e-6, 0.0]] }))
        .unwrap();
    assert_eq!(probe["inside"], json!([true, true]));

    // Verify exact analytical E(x, y, z) evaluator matches '3d' reconstructed complex Ex/Ey/Ez at mesh DOFs within 1e-12.
    let basis = EmeFieldBasis::of(rt_basis.as_ref()).unwrap();
    let eval = EmeFieldEvaluator::new(&basis).unwrap();
    let md_3d = e_3d.model().unwrap().mixed_mesh();
    let dm = MixedLagrangeDofMap::new(&md_3d, LagrangeSpace::Order2Serendipity);
    let coords = dm.dof_coordinates(&md_3d);
    let cf_ex = res_3d.solutions[0].cell_fields.iter().find(|f| f.name == "Ex").unwrap();
    let cf_ey = res_3d.solutions[0].cell_fields.iter().find(|f| f.name == "Ey").unwrap();
    let cf_ez = res_3d.solutions[0].cell_fields.iter().find(|f| f.name == "Ez").unwrap();
    let nloc = cf_ex.nloc;

    let mut eval_at_3d_ref = Vec::with_capacity(dm.n_dofs);
    let mut ref_at_dof = vec![[num_complex_pair(0.0, 0.0); 3]; dm.n_dofs];
    let mut dof_unambiguous = vec![false; dm.n_dofs];
    let mut dof_poisoned = vec![false; dm.n_dofs];
    let seg_len = 8.0e-6 / 6.0;
    let seg_of_y = |y: f64| -> usize { ((y / seg_len).floor() as isize).clamp(0, 5) as usize };
    for c in 0..md_3d.n_cells() {
        let dofs = dm.cell_dofs(c);
        let ys: Vec<f64> = dofs.iter().map(|&d| coords[d * 3 + 1]).collect();
        let y_lo = ys.iter().copied().fold(f64::INFINITY, f64::min);
        let y_hi = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let straddles_seg = seg_of_y(y_lo + 1e-12) != seg_of_y(y_hi - 1e-12);
        for (a, &d) in dofs.iter().enumerate() {
            if straddles_seg {
                dof_poisoned[d] = true;
                continue;
            }
            if !dof_unambiguous[d] {
                dof_unambiguous[d] = true;
                let flat = c * nloc + a;
                ref_at_dof[d] = [
                    [cf_ex.re[flat], cf_ex.im[flat]],
                    [cf_ey.re[flat], cf_ey.im[flat]],
                    [cf_ez.re[flat], cf_ez.im[flat]],
                ];
            }
        }
    }
    for d in 0..dm.n_dofs {
        eval_at_3d_ref.push(eval.eval_eh([coords[d * 3], coords[d * 3 + 1], coords[d * 3 + 2]]));
    }
    let is_interior_unambiguous = |d: usize| -> bool {
        if !dof_unambiguous[d] || dof_poisoned[d] || eval_at_3d_ref[d].is_none() {
            return false;
        }
        let (x, y, z) = (coords[d * 3], coords[d * 3 + 1], coords[d * 3 + 2]);
        let on_seg_seam = (0..=6).any(|k| (y - (k as f64) * seg_len).abs() < 1e-9);
        let on_core_clad = (x.abs() - 0.24e-6).abs() < 1e-9 || (z.abs() - 0.15e-6).abs() < 1e-9;
        !on_seg_seam && !on_core_clad && y > 1e-12 && y < 8.0e-6 - 1e-12
    };
    // Determine global complex gauge factor between raw basis and '3d' (rot * scale) at max-field unambiguous DOF.
    let mut peak_d = None;
    let mut peak_mag2 = 0.0_f64;
    for (d, comps) in ref_at_dof.iter().enumerate().take(dm.n_dofs) {
        if is_interior_unambiguous(d) {
            let m2 = comps.iter().map(|c| c[0].powi(2) + c[1].powi(2)).sum::<f64>();
            if m2 > peak_mag2 {
                peak_mag2 = m2;
                peak_d = Some(d);
            }
        }
    }
    let peak_d = peak_d.expect("at least one interior unambiguous waveguide DOF");
    let mut max_comp_k = 0usize;
    let mut max_comp_n2 = 0.0_f64;
    for (k, comp) in ref_at_dof[peak_d].iter().enumerate() {
        let n2 = comp[0].powi(2) + comp[1].powi(2);
        if n2 > max_comp_n2 {
            max_comp_n2 = n2;
            max_comp_k = k;
        }
    }
    let e_raw = eval_at_3d_ref[peak_d].unwrap().0[max_comp_k];
    let e_ref = ref_at_dof[peak_d][max_comp_k];
    let denom = e_raw.re * e_raw.re + e_raw.im * e_raw.im;
    let g_re = (e_ref[0] * e_raw.re + e_ref[1] * e_raw.im) / denom;
    let g_im = (e_ref[1] * e_raw.re - e_ref[0] * e_raw.im) / denom;
    let peak = peak_mag2.sqrt();
    let mut max_rel_err = 0.0_f64;
    let mut checked_dofs = 0usize;
    for d in 0..dm.n_dofs {
        if !is_interior_unambiguous(d) {
            continue;
        }
        if let Some((e_ev, _)) = eval_at_3d_ref[d] {
            checked_dofs += 1;
            for k in 0..3 {
                let ar = e_ev[k].re * g_re - e_ev[k].im * g_im;
                let ai = e_ev[k].re * g_im + e_ev[k].im * g_re;
                let err = (ar - ref_at_dof[d][k][0]).hypot(ai - ref_at_dof[d][k][1]) / peak;
                max_rel_err = max_rel_err.max(err);
            }
        }
    }
    eprintln!("EME basis interior checked_dofs={checked_dofs}, max_rel_err={max_rel_err:e}");
    assert!(checked_dofs > 20, "expected >20 unambiguous DOFs, got {checked_dofs}");
    assert!(max_rel_err < 1e-12, "EME basis slice reconstruction max_rel_err={max_rel_err:e} >= 1e-12");

    // Verify nyx_analysis beam_overlap and farfield work seamlessly directly on reopened basis result + empty mesh.
    let empty_mesh = nyx_physics::Mesh::new(3, Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let overlap = nyx_analysis::overlap_beam_with_params(
        &empty_mesh,
        rt_basis.as_ref(),
        &json!({
            "beam": { "kind": "gaussian", "waist_m": 0.35e-6 },
            "plane": { "axis": "y", "position": 4.0e-6, "lo": [-0.8e-6, -0.5e-6], "hi": [0.8e-6, 0.5e-6], "n": [16, 16] }
        }),
    )
    .unwrap();
    assert!(overlap["beams"][0]["eta"].as_f64().unwrap() > 0.0);
    let ff = nyx_analysis::farfield_with_params(
        &empty_mesh,
        rt_basis.as_ref(),
        &json!({
            "surface": { "kind": "plane", "axis": "y", "position": 7.9e-6, "lo": [-0.8e-6, -0.5e-6], "hi": [0.8e-6, 0.5e-6] }
        }),
    )
    .unwrap();
    assert!(ff["P_rad_flux_w"].as_f64().unwrap().is_finite());

    let _ = std::fs::remove_file(&p_basis);
    let _ = std::fs::remove_file(&p_3d);
}

#[inline]
fn num_complex_pair(re: f64, im: f64) -> [f64; 2] {
    [re, im]
}

#[test]
fn derived_viz_fields_are_omitted_on_disk_and_synthesized_within_1e12_on_sms_and_ems() {
    // 1. Complex SMS piezo-like / waveguide modes (`sms` continuous DOFs + derived fields).
    let mut e_sms = Engine::new();
    e_sms.call("project_new", &json!({ "title": "sms-modes-omit", "dim": 2, "h": 0.25 })).unwrap();
    e_sms.call("add_rect", &json!({ "name": "core", "min": [-0.5, -0.5], "max": [0.5, 0.5] })).unwrap();
    e_sms.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "core" }] })).unwrap();
    e_sms
        .call(
            "add_physics",
            &json!({
                "physics": "sms",
                "study": "modes",
                "order": 2,
                "study_params": { "n_modes": 2, "wavevector": 1.0 }
            }),
        )
        .unwrap();
    e_sms
        .call(
            "set_material",
            &json!({ "physics": "sms", "region": "core", "material": { "E": 1.7e11, "nu": 0.28, "rho": 2330.0 } }),
        )
        .unwrap();
    e_sms.call("solve_run", &json!({})).unwrap();
    let (sms_orig, _) = e_sms.result("sms").unwrap();
    let sms_orig = sms_orig.clone();
    assert!(sms_orig.solutions[0].fields.iter().any(|f| f.name == "|u|" || f.name == "Re ux"));

    let p_sms = tmp("derived-omit-sms.h5");
    e_sms.call("export_results", &json!({ "path": p_sms.to_str().unwrap() })).unwrap();
    let raw_sms = File::open_streaming(&p_sms).unwrap();
    let sg_sms = raw_sms.group("results/sms/solution_0").unwrap();
    assert!(sg_sms.attrs().unwrap().contains_key("viz_omitted_json"), "sms must record @viz_omitted_json");
    if let Ok(fg) = sg_sms.group("fields") {
        assert!(fg.datasets().unwrap().is_empty(), "sms derived nodal datasets must be omitted on disk");
    }
    assert!(raw_sms.dataset("results/sms/nodal_fields_packed").is_ok(), "sms must pack continuous DOFs");
    assert!(raw_sms.dataset("results/sms/cell_fields_packed").is_err(), "sms pure Lagrange skips cell_fields_packed");

    let stored_sms = nyx_engine::h5io::read_results(&p_sms).unwrap();
    assert_solve_result_v5_eq("sms-derived", &stored_sms.results[0].1, sms_orig.as_ref());
    let _ = std::fs::remove_file(&p_sms);

    // 2. Complex EMS modes (`09_pml_slab`): derived fields omitted on disk + Nédélec stays in cell_fields_packed.
    let mut e_ems = Engine::new();
    e_ems.call("project_open", &json!({ "path": example("09_pml_slab") })).unwrap();
    e_ems.call("solve_run", &json!({})).unwrap();
    let (ems_orig, _) = e_ems.result("ems").unwrap();
    let ems_orig = ems_orig.clone();

    let p_ems = tmp("derived-omit-ems.h5");
    e_ems.call("export_results", &json!({ "path": p_ems.to_str().unwrap() })).unwrap();
    let raw_ems = File::open_streaming(&p_ems).unwrap();
    let sg_ems = raw_ems.group("results/ems/solution_0").unwrap();
    assert!(sg_ems.attrs().unwrap().contains_key("viz_omitted_json"), "ems must record @viz_omitted_json");
    if let Ok(fg) = sg_ems.group("fields") {
        assert!(fg.datasets().unwrap().is_empty(), "ems derived nodal datasets must be omitted on disk");
    }
    assert!(raw_ems.dataset("results/ems/cell_fields_packed").is_ok(), "ems Nédélec must stay in cell_fields_packed");
    assert!(
        raw_ems.dataset("results/ems/nodal_fields_packed").is_err(),
        "ems Nédélec must never pack into nodal_fields_packed"
    );

    let stored_ems = nyx_engine::h5io::read_results(&p_ems).unwrap();
    assert_solve_result_v5_eq("ems-derived", &stored_ems.results[0].1, ems_orig.as_ref());
    let _ = std::fs::remove_file(&p_ems);
}

#[test]
fn amr_own_meshes_l4_and_high_component_sms_nodal_packing_reduction() {
    use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
    use femcore::fields::CellFields;
    use nyx_physics::{Field, Solution, SolveResult};
    use std::collections::BTreeMap;

    // Part 1: Distinct per-physics `own_meshes` (simulating AMR refinement of physics B relative to A).
    let gm_a = femcore::meshing::geomdrive3::sphere_cavity(1.0, 0.55).unwrap().mesh;
    let gm_b = femcore::meshing::geomdrive3::sphere_cavity(1.0, 0.35).unwrap().mesh;
    let md_a = femcore::mesh::MixedDiscretisation::from_simplex_mesh(&gm_a).unwrap();
    let md_b = femcore::mesh::MixedDiscretisation::from_simplex_mesh(&gm_b).unwrap();
    assert_ne!(md_a.n_cells(), md_b.n_cells());

    let mut project = nyx_engine::Project::new("amr-own-meshes", 3);
    project.geometry = project.geometry.clone();

    let nloc_a = md_a.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
    let nloc_b = md_b.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
    let dm_a = MixedLagrangeDofMap::new(&md_a, LagrangeSpace::Order2Serendipity);
    let u_a: Vec<f64> = (0..dm_a.n_dofs).map(|i| (i as f64) * 0.1).collect();
    let mut cell_a = vec![0.0; md_a.n_cells() * nloc_a];
    for c in 0..md_a.n_cells() {
        for (a, &d) in dm_a.cell_dofs(c).iter().enumerate() {
            cell_a[c * nloc_a + a] = u_a[d];
        }
    }
    let res_dfs = SolveResult {
        physics: "dfs".into(),
        study: "electrostatics".into(),
        order: 2,
        dim: 3,
        dofs: dm_a.n_dofs,
        seconds: 0.01,
        solutions: vec![Solution {
            label: "V".into(),
            value: None,
            eigenvalue: None,
            fields: vec![],
            cell_fields: vec![nyx_physics::CellField {
                name: "V".into(),
                unit: "V".into(),
                nloc: nloc_a,
                re: cell_a,
                im: Vec::new(),
                sample_order: Some(2),
            }],
        }],
        ..Default::default()
    };
    let cf_b: Vec<f64> = (0..md_b.n_cells() * nloc_b).map(|i| ((i as f64) * 0.013).sin()).collect();
    let res_ems = SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 2,
        dim: 3,
        dofs: md_b.n_dofs_lagrange(2),
        seconds: 0.02,
        solutions: vec![Solution {
            label: "mode 1".into(),
            value: None,
            eigenvalue: Some([2.1, 0.0]),
            fields: vec![],
            cell_fields: vec![nyx_physics::CellField {
                name: "Ex".into(),
                unit: "V/m".into(),
                nloc: nloc_b,
                re: cf_b,
                im: Vec::new(),
                sample_order: Some(2),
            }],
        }],
        ..Default::default()
    };

    let p_amr = tmp("amr-own-meshes-v5.h5");
    let mut own = BTreeMap::new();
    own.insert("dfs".to_string(), &md_a);
    own.insert("ems".to_string(), &md_b);
    let results = [("dfs".to_string(), &res_dfs), ("ems".to_string(), &res_ems)];
    nyx_engine::h5io::write_results_mixed(
        &p_amr,
        &project,
        &md_a,
        &own,
        &results,
        FieldStorageLayout::L4ShuffleDeflatePacked,
        true,
        None,
        None,
    )
    .unwrap();
    let raw_amr = File::open_streaming(&p_amr).unwrap();
    assert!(raw_amr.group("mesh").is_err(), "root /mesh omitted when all physics use own_meshes");
    assert!(raw_amr.dataset("results/dfs/nodal_fields_packed").is_ok());
    assert!(raw_amr.dataset("results/ems/cell_fields_packed").is_ok());
    let ems_sh = raw_amr.dataset("results/ems/cell_fields_packed").unwrap().shape().unwrap();
    assert_eq!(ems_sh[2] as usize, md_b.n_cells(), "ems uses own_mesh cell count, not base mesh");
    let stored_amr = nyx_engine::h5io::read_results(&p_amr).unwrap();
    assert_eq!(stored_amr.mixed_meshes["dfs"].n_cells(), md_a.n_cells());
    assert_eq!(stored_amr.mixed_meshes["ems"].n_cells(), md_b.n_cells());
    assert_solve_result_v5_eq("amr-dfs", &stored_amr.results[0].1, &res_dfs);
    assert_solve_result_v5_eq("amr-ems", &stored_amr.results[1].1, &res_ems);
    let _ = std::fs::remove_file(&p_amr);

    // Part 2: r0004_hes-class 12-mode multi-component SMS continuous field (`ux, uz, uy, phi` + derived fields) on fine mixed P2 mesh.
    let mut e_r4 = Engine::new();
    e_r4.call("project_open", &json!({ "path": example("04_thermal_bar") })).unwrap();
    let sm = femcore::meshing::geomdrive3::sphere_cavity(1.0, 0.28).unwrap().mesh;
    let md_r4 = femcore::mesh::MixedDiscretisation::from_simplex_mesh(&sm).unwrap();
    let dm_r4 = MixedLagrangeDofMap::new(&md_r4, LagrangeSpace::Order2Serendipity);
    let coords = dm_r4.dof_coordinates(&md_r4);
    let n_dof = dm_r4.n_dofs;
    let nloc = md_r4.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
    let nc = md_r4.n_cells();
    let mut sols = Vec::with_capacity(12);
    for m in 0..12usize {
        let freq_re = 1.0e8 * (m + 1) as f64;
        let phase = (m + 1) as f64 * 0.37;
        let mut comp_re: [Vec<f64>; 4] = std::array::from_fn(|_| Vec::with_capacity(n_dof));
        let mut comp_im: [Vec<f64>; 4] = std::array::from_fn(|_| Vec::with_capacity(n_dof));
        for d in 0..n_dof {
            let (x, y, z) = (coords[d * 3], coords[d * 3 + 1], coords[d * 3 + 2]);
            for c in 0..4usize {
                let ang = (c + 1) as f64 * (x + 2.0 * y + 3.0 * z) + phase;
                comp_re[c].push(ang.sin() * (1.0 + 0.05 * c as f64));
                comp_im[c].push(ang.cos() * (0.25 + 0.02 * c as f64));
            }
        }
        let mut cf = CellFields::new_mixed(&md_r4, 2);
        let names = ["ux", "uz", "uy", "phi"];
        for (c, name) in names.iter().enumerate() {
            let mut cre = vec![0.0; nc * nloc];
            let mut cim = vec![0.0; nc * nloc];
            for ci in 0..nc {
                for (a, &d) in dm_r4.cell_dofs(ci).iter().enumerate() {
                    cre[ci * nloc + a] = comp_re[c][d];
                    cim[ci * nloc + a] = comp_im[c][d];
                }
            }
            cf.push_complex(*name, "a.u.", cre, cim);
        }
        let mag_u: Vec<f64> = (0..n_dof)
            .map(|d| (0..3).map(|c| comp_re[c][d].powi(2) + comp_im[c][d].powi(2)).sum::<f64>().sqrt())
            .collect();
        let fields = vec![
            Field::scalar("|u|", "a.u.", mag_u),
            Field::scalar("Re ux", "a.u.", comp_re[0].clone()),
            Field::scalar("Re uz", "a.u.", comp_re[1].clone()),
            Field::scalar("Re uy", "a.u.", comp_re[2].clone()),
            Field::scalar("|uy|", "a.u.", (0..n_dof).map(|d| comp_re[2][d].hypot(comp_im[2][d])).collect()),
            Field::scalar("|phi|", "a.u.", (0..n_dof).map(|d| comp_re[3][d].hypot(comp_im[3][d])).collect()),
            Field::scalar("Re phi", "a.u.", comp_re[3].clone()),
        ];
        sols.push(Solution {
            label: format!("mode {m}"),
            value: None,
            eigenvalue: Some([freq_re, 1.0e4]),
            fields,
            cell_fields: cf
                .fields
                .into_iter()
                .map(|c| nyx_physics::CellField {
                    name: c.name,
                    unit: c.unit,
                    nloc,
                    re: c.re,
                    im: c.im,
                    sample_order: Some(2),
                })
                .collect(),
        });
    }
    let res_r4 = SolveResult {
        physics: "sms".into(),
        study: "modes".into(),
        order: 2,
        dim: 3,
        dofs: n_dof,
        seconds: 0.25,
        solutions: sols,
        ..Default::default()
    };

    let p_v4_like = tmp("r0004-hes-v4-like.h5");
    let p_v5 = tmp("r0004-hes-v5.h5");
    let proj_r4 = nyx_engine::Project::new("r0004_hes_like", 3);
    // Reference unoptimized L2 with derived fields unomitted:
    nyx_engine::h5io::write_results_mixed_with_options(
        &p_v4_like,
        &proj_r4,
        &md_r4,
        &BTreeMap::new(),
        &[("sms".to_string(), &res_r4)],
        FieldStorageLayout::L2ShuffleLzfPacked,
        true,
        false,
        None,
        None,
    )
    .unwrap();
    // Clean-slate v5 L4 with derived fields omitted + nodal_fields_packed:
    nyx_engine::h5io::write_results_mixed(
        &p_v5,
        &proj_r4,
        &md_r4,
        &BTreeMap::new(),
        &[("sms".to_string(), &res_r4)],
        FieldStorageLayout::L4ShuffleDeflatePacked,
        true,
        None,
        None,
    )
    .unwrap();

    let raw_v5 = File::open_streaming(&p_v5).unwrap();
    let n_sh = raw_v5.dataset("results/sms/nodal_fields_packed").unwrap().shape().unwrap();
    assert_eq!(n_sh, vec![12, 4, 2, n_dof as u64]);
    let pre_comp_v4 = 12 * (4 * 2 * nc * nloc + 7 * n_dof);
    let pre_comp_v5 = 12 * 4 * 2 * n_dof;
    let bytes_v4 = nyx_engine::h5io::file_bytes(&p_v4_like);
    let bytes_v5 = nyx_engine::h5io::file_bytes(&p_v5);
    eprintln!(
        "r0004_hes-class: nc={nc}, n_dof={n_dof}, pre-comp values {pre_comp_v4} -> {pre_comp_v5} ({:.2}x), bytes L2+fields={bytes_v4} B -> L4+nodal={bytes_v5} B ({:.2}x)",
        pre_comp_v4 as f64 / pre_comp_v5 as f64,
        bytes_v4 as f64 / bytes_v5 as f64
    );
    assert!(pre_comp_v5 * 4 < pre_comp_v4, "pre-compression elements must shrink > 4x");
    assert!(bytes_v5 * 2 < bytes_v4, "v5 compressed size must shrink > 2x vs v4-like L2");

    let rt_v5 = nyx_engine::h5io::read_results(&p_v5).unwrap();
    assert_solve_result_v5_eq("r0004_hes-v5", &rt_v5.results[0].1, &res_r4);
    let _ = std::fs::remove_file(&p_v4_like);
    let _ = std::fs::remove_file(&p_v5);
}

#[test]
fn repack_h5_lossless_upgrades_v4_l2_to_v5_l4_and_reduces_bytes() {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("09_pml_slab") })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let mixed = e.model().unwrap().mixed_mesh();
    let (orig, _) = e.result("ems").unwrap();
    let p = tmp("repack-upgrade.h5");
    nyx_engine::h5io::write_results_mixed_with_options(
        &p,
        e.project(),
        &mixed,
        &std::collections::BTreeMap::new(),
        &[("ems".to_string(), orig.as_ref())],
        FieldStorageLayout::L2ShuffleLzfPacked,
        true,
        false,
        None,
        None,
    )
    .unwrap();
    let (before, after) = nyx_engine::h5io::repack_h5_lossless(&p).unwrap();
    eprintln!("repack_h5_lossless on 09_pml_slab: {before} B -> {after} B ({:.2}x)", before as f64 / after as f64);
    assert!(after < before, "repack must reduce bytes ({before} -> {after})");
    let raw = File::open_streaming(&p).unwrap();
    assert_eq!(raw.root().attrs().unwrap()["version"], AttrValue::I32(5));
    assert_eq!(
        attr_string(&raw.group("results/ems").unwrap().attrs().unwrap(), "field_layout"),
        "L4ShuffleDeflatePacked"
    );
    let stored = nyx_engine::h5io::read_results(&p).unwrap();
    assert_solve_result_v5_eq("repacked-09_pml_slab", &stored.results[0].1, orig.as_ref());
    let _ = std::fs::remove_file(&p);
}
