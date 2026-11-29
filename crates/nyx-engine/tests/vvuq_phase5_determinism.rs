// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Phase 5 thread-count determinism gate (`H-03` / `VERSIONS.md:177`):
//! Runs identical solves in isolated subprocesses under `NYX_THREADS=1` and `NYX_THREADS=4`,
//! verifying that root attribute `nyx_threads` records each child's thread count (`1` vs `4`)
//! while `/project`, `/provenance`, `/mesh/*`, and `/results/*` datasets are bit-for-bit identical (`0 ULP`).
#![cfg(feature = "hdf5")]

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

    let mut files: Vec<(usize, PathBuf)> = Vec::new();
    for nt in [1usize, 4usize] {
        let h5_path = dir.join(format!("det_t{nt}.h5"));
        let status = std::process::Command::new(&exe)
            .args(["--exact", "determinism_child_runner", "--ignored", "--nocapture"])
            .env("NYX_THREADS", nt.to_string())
            .env("NYX_FACTOR_THREADS", "1")
            .env("NYX_DET_OUT", &h5_path)
            .status()
            .expect("spawn child solve");
        assert!(status.success(), "child solve failed for NYX_THREADS={nt}: {status}");
        files.push((nt, h5_path));
    }

    let read_root_attr_i64 = |p: &Path, key: &str| -> i64 {
        let f = File::open_streaming(p).unwrap();
        let attrs = f.root().attrs().unwrap();
        attrs[key].as_i64().unwrap_or_else(|| attrs[key].as_u64().unwrap() as i64)
    };
    assert_eq!(read_root_attr_i64(&files[0].1, "nyx_threads"), 1);
    assert_eq!(read_root_attr_i64(&files[1].1, "nyx_threads"), 4);

    let mut s1 = nyx_engine::h5io::read_results(&files[0].1).unwrap();
    let mut s4 = nyx_engine::h5io::read_results(&files[1].1).unwrap();
    assert_eq!(s1.project, s4.project);
    assert_eq!(s1.mesh.dim, s4.mesh.dim);
    assert_eq!(s1.mesh.points, s4.mesh.points);
    assert_eq!(s1.mesh.cells, s4.mesh.cells);
    assert_eq!(s1.mesh.cell_labels, s4.mesh.cell_labels);
    assert_eq!(s1.mesh.facets, s4.mesh.facets);
    assert_eq!(s1.mesh.facet_labels, s4.mesh.facet_labels);
    // Wall-clock duration differs between subprocess runs; zero it before structural equality check.
    for (_, r) in &mut s1.results {
        r.seconds = 0.0;
        r.log.clear();
    }
    for (_, r) in &mut s4.results {
        r.seconds = 0.0;
        r.log.clear();
    }
    assert_eq!(s1.results, s4.results);

    let dump = |p: &Path| {
        let f = File::open_streaming(p).unwrap();
        let mut map = BTreeMap::new();
        collect_datasets(&f.root(), "", &mut map);
        map.retain(|k, _| !k.ends_with("/log"));
        map
    };
    assert_eq!(dump(&files[0].1), dump(&files[1].1), "HDF5 datasets differ between NYX_THREADS=1 and 4");

    let _ = std::fs::remove_dir_all(&dir);
}
