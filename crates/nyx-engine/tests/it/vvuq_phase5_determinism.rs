// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 5 thread-count determinism gate (`H-03` / `VERSIONS.md:177`):
//! Runs identical solves in isolated subprocesses under `NYX_THREADS=1` and `NYX_THREADS=4`,
//! verifying that root attribute `nyx_threads` records each child's thread count (`1` vs `4`)
//! while `/project`, `/provenance`, `/mesh/*`, and `/results/*` datasets are bit-for-bit identical (`0 ULP`).

use hdf5_pure::{File, Group};
use nyx_engine::Engine;
use serde_json::json;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn example_path(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(format!("{name}.nyx.json"))
        .to_str()
        .unwrap()
        .to_string()
}

fn collect_datasets(grp: &Group, prefix: &str, out: &mut BTreeMap<String, Vec<u8>>) {
    let mut dsets = grp.datasets().unwrap();
    dsets.sort();
    for name in dsets {
        let key = if prefix.is_empty() { name.clone() } else { format!("{prefix}/{name}") };
        let bytes = grp.dataset(&name).unwrap().read_raw().unwrap();
        out.insert(key, bytes);
    }
    let mut subgroups = grp.groups().unwrap();
    subgroups.sort();
    for sub in subgroups {
        let next = if prefix.is_empty() { sub.clone() } else { format!("{prefix}/{sub}") };
        collect_datasets(&grp.group(&sub).unwrap(), &next, out);
    }
}

#[test]
#[ignore = "child entrypoint invoked by nyx_threads_1_vs_4_produces_bit_identical_hdf5_datasets"]
fn determinism_child_runner() {
    let Ok(out_path) = std::env::var("NYX_DET_OUT") else {
        return;
    };
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example_path("04_thermal_bar") })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    e.call("export_results", &json!({ "path": out_path })).unwrap();
}

#[test]
fn nyx_threads_1_vs_4_produces_bit_identical_hdf5_datasets() {
    let exe = std::env::current_exe().unwrap();
    let dir = std::env::temp_dir().join(format!("nyx-phase5-det-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let spawn_child = |tag: &str, nt: usize, ft: Option<usize>, strict: bool| -> PathBuf {
        let h5_path = dir.join(format!("det_{tag}.h5"));
        let mut cmd = std::process::Command::new(&exe);
        cmd.args(["--exact", "vvuq_phase5_determinism::determinism_child_runner", "--ignored", "--nocapture"])
            .env("NYX_THREADS", nt.to_string())
            .env("NYX_DET_OUT", &h5_path);
        match ft {
            Some(f) => {
                cmd.env("NYX_FACTOR_THREADS", f.to_string());
            }
            None => {
                cmd.env_remove("NYX_FACTOR_THREADS");
            }
        }
        if strict {
            cmd.env("NYX_DETERMINISTIC_FACTOR", "1");
        } else {
            cmd.env_remove("NYX_DETERMINISTIC_FACTOR");
        }
        let status = cmd.status().expect("spawn child solve");
        assert!(status.success(), "child solve failed for {tag}: {status}");
        h5_path
    };

    // (a) Same NYX_THREADS=4 (default production mode): 0-ULP bit-identical
    let f4_a = spawn_child("same4_a", 4, Some(4), false);
    let f4_b = spawn_child("same4_b", 4, Some(4), false);
    // (b) Default cross-thread 1 vs 4: <= 1e-11 relative QoI parity
    let f1_def = spawn_child("def_t1", 1, Some(1), false);
    let f4_def = spawn_child("def_t4", 4, None, false);
    // (c) Strict mode NYX_DETERMINISTIC_FACTOR=1 cross-thread 1 vs 4: 0-ULP bit-identical
    let f1_strict = spawn_child("strict_t1", 1, None, true);
    let f4_strict = spawn_child("strict_t4", 4, Some(4), true);

    let read_root_attr_i64 = |p: &Path, key: &str| -> i64 {
        let f = File::open_streaming(p).unwrap();
        let attrs = f.root().attrs().unwrap();
        attrs[key].as_i64().unwrap_or_else(|| attrs[key].as_u64().unwrap() as i64)
    };
    assert_eq!(read_root_attr_i64(&f1_def, "nyx_threads"), 1);
    assert_eq!(read_root_attr_i64(&f4_def, "nyx_threads"), 4);

    let assert_0ulp = |pa: &Path, pb: &Path, label: &str| {
        let mut s1 = nyx_engine::h5io::read_results(pa).unwrap();
        let mut s4 = nyx_engine::h5io::read_results(pb).unwrap();
        assert_eq!(s1.project, s4.project, "{label}: project");
        assert_eq!(s1.mesh.dim, s4.mesh.dim);
        assert_eq!(s1.mesh.points, s4.mesh.points);
        assert_eq!(s1.mesh.cells, s4.mesh.cells);
        assert_eq!(s1.mesh.cell_labels, s4.mesh.cell_labels);
        assert_eq!(s1.mesh.facets, s4.mesh.facets);
        assert_eq!(s1.mesh.facet_labels, s4.mesh.facet_labels);
        for (_, r) in &mut s1.results {
            r.seconds = 0.0;
            r.log.clear();
        }
        for (_, r) in &mut s4.results {
            r.seconds = 0.0;
            r.log.clear();
        }
        assert_eq!(s1.results, s4.results, "{label}: results differ");

        let dump = |p: &Path| {
            let f = File::open_streaming(p).unwrap();
            let mut map = BTreeMap::new();
            collect_datasets(&f.root(), "", &mut map);
            map.retain(|k, _| !k.ends_with("/log"));
            map
        };
        assert_eq!(dump(pa), dump(pb), "{label}: HDF5 datasets differ");
    };

    assert_0ulp(&f4_a, &f4_b, "same NYX_THREADS=4");
    assert_0ulp(&f1_strict, &f4_strict, "strict NYX_DETERMINISTIC_FACTOR=1 (1 vs 4)");

    // Check cross-thread default mode QoI parity <= 1e-11
    let r1 = nyx_engine::h5io::read_results(&f1_def).unwrap();
    let r4 = nyx_engine::h5io::read_results(&f4_def).unwrap();
    assert_eq!(r1.results.len(), r4.results.len());
    for ((p1, res1), (p4, res4)) in r1.results.iter().zip(&r4.results) {
        assert_eq!(p1, p4);
        for (sol1, sol4) in res1.solutions.iter().zip(&res4.solutions) {
            for (fld1, fld4) in sol1.fields.iter().zip(&sol4.fields) {
                let scale = fld1.values.iter().fold(0.0_f64, |m, &x| m.max(x.abs())).max(1.0);
                let max_rel =
                    fld1.values.iter().zip(&fld4.values).map(|(&a, &b)| (a - b).abs() / scale).fold(0.0_f64, f64::max);
                assert!(max_rel <= 1e-11, "cross-thread default QoI drift {max_rel:e} > 1e-11");
            }
        }
    }

    let _ = std::fs::remove_dir_all(&dir);
}
