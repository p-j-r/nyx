// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Deterministic Morton-keyed MIS parallel 3D `cdt3d` and `adapt3d` verification:
//! 1. Verifies strict `0 ULP` bit-identical `CellMesh<3>` digests (`canonical_mixed_mesh_digest`)
//!    across `NYX_THREADS = 1, 2, 4, 8` and `par::set_active_budget(1/4)` on:
//!    - Non-periodic 3D CAD PLC (`cdt3d`)
//!    - Periodic 3D CAD PLC (`cdt3d` with `PeriodicFacePair3`)
//!    - 3D adaptive meshing (`MesherRequest::Adaptive` and `adapt3`)
//! 2. Benchmarks `NYX_THREADS=1` vs `NYX_THREADS=4` on heavy 3D `cdt3d` and `adapt3d` meshes
//!    and reports real measured timings and speedup (`t_1 / t_4`).

use femcore::adapt::drive3::adapt3;
use femcore::adapt::metric::{from_sizes, Sym};
use femcore::adapt::ops3::AdaptOptions3;
use femcore::adapt::topo3::TopoOptions3;
use femcore::adapt::work::simplex_from_adapt;
use femcore::mesh::cells::canonical_mixed_mesh_digest;
use femcore::mesh::fixtures::box_tet;
use femcore::mesh::Mesh;
use femcore::meshing::cdt3d::{plc_input_from_tagged_filtered, tetrahedralize_plc, Cdt3dOptions};
use femcore::meshing::request::{mesh_request, MeshRequest, MesherRequest};
use geom::eval::Tier;
use geom::model::{Axis, Model};
use geom::select::Selector;
use std::collections::BTreeMap;
use std::process::Command;
use std::time::Instant;

fn digest_hex(d: [u8; 32]) -> String {
    let mut s = String::with_capacity(64);
    for b in d {
        s.push_str(&format!("{b:02x}"));
    }
    s
}

fn cdt3d_digest_and_counts(out: &femcore::meshing::cdt3d::Cdt3dOutput) -> ([u8; 32], usize, usize) {
    let sm = out.to_simplex_mesh().expect("valid cdt3d SimplexMesh");
    let Mesh::D3(cm3) = Mesh::from_solver_mesh(&sm).expect("3D CellMesh") else {
        panic!("expected 3D CellMesh");
    };
    (
        canonical_mixed_mesh_digest(&cm3),
        cm3.points.len(),
        cm3.n_cells(),
    )
}

fn build_nonperiodic_cad_plc(max_edge_len: f64) -> femcore::meshing::cdt3d::PlcInput3 {
    let mut m = Model::new_3d();
    let air = m.box_("air", (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0));
    let cx = m.cylinder_along("cx", Axis::X, (-1.2, -0.55, 0.0), 0.35, 2.4);
    let cz = m.cylinder_along("cz", Axis::Z, (0.0, 0.55, -1.2), 0.35, 2.4);
    m.overlay(&[("air", air), ("cx", cx), ("cz", cz)]);
    let ev = m.eval(Tier::Complex).expect("eval CAD PLC");
    let labels = ev.label_map().expect("label map");
    let plc = ev.tagged_plc().expect("tagged plc");
    let region_h = vec![max_edge_len; labels.domains.len()];
    let face_h = BTreeMap::new();
    let skip = vec![false; labels.domains.len()];
    plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip)
}

fn build_periodic_cad_plc(max_edge_len: f64) -> femcore::meshing::cdt3d::PlcInput3 {
    let px = 1.0;
    let py = 1.1;
    let pz = 0.9;
    let mut m = Model::new_3d();
    let host = m.box_("host", (0.0, 0.0, 0.0), (px, py, pz));
    let cyl = m.cylinder_along("cyl", Axis::Z, (0.5 * px, 0.5 * py, 0.0), 0.18, pz);
    let mid_bar = m.box_("bar", (-0.1, -0.1, 0.0), (px + 0.1, py + 0.1, 0.45));
    let spl = m.split("split_cell", host, mid_bar);
    m.overlay(&[("Host", spl), ("Core", cyl)]);
    m.periodic(
        "px",
        Selector::parse("outer & plane(x = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(x = {px:e})")).unwrap(),
        (px, 0.0, 0.0),
    );
    m.periodic(
        "py",
        Selector::parse("outer & plane(y = 0)").unwrap(),
        Selector::parse(&format!("outer & plane(y = {py:e})")).unwrap(),
        (0.0, py, 0.0),
    );

    let ev = m.eval(Tier::Complex).expect("eval periodic PLC");
    let labels = ev.label_map().expect("label map");
    let plc = ev.tagged_plc().expect("tagged plc");
    let region_h = vec![max_edge_len; labels.domains.len()];
    let face_h = BTreeMap::new();
    let skip = vec![false; labels.domains.len()];
    plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip)
}

fn run_nonperiodic_cdt3d_case(max_edge_len: f64) -> (String, usize, usize, f64) {
    let plc_in = build_nonperiodic_cad_plc(max_edge_len);
    let t0 = Instant::now();
    let out = tetrahedralize_plc(
        &plc_in,
        &Cdt3dOptions {
            max_edge_len: Some(max_edge_len),
            ..Default::default()
        },
    )
    .expect("nonperiodic cdt3d");
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    let (d, nv, nt) = cdt3d_digest_and_counts(&out);
    (digest_hex(d), nv, nt, ms)
}

fn run_periodic_cdt3d_case(max_edge_len: f64) -> (String, usize, usize, f64) {
    let plc_in = build_periodic_cad_plc(max_edge_len);
    let t0 = Instant::now();
    let out = tetrahedralize_plc(
        &plc_in,
        &Cdt3dOptions {
            max_edge_len: Some(max_edge_len),
            ..Default::default()
        },
    )
    .expect("periodic cdt3d");
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    let (d, nv, nt) = cdt3d_digest_and_counts(&out);
    (digest_hex(d), nv, nt, ms)
}

fn run_adapt3d_model_case(h: f64) -> (String, usize, usize, f64) {
    let mut m = Model::new_3d();
    let host = m.box_("host", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
    let cyl = m.cylinder_along("cyl", Axis::Z, (0.0, 0.0, -0.6), 0.35, 1.2);
    m.overlay(&[("host", host), ("cyl", cyl)]);
    let req = MeshRequest {
        h,
        mesher: MesherRequest::Adaptive {
            scale: 1.0,
            grade: 0.4,
            max_cells: None,
        },
        curved: true,
        ..MeshRequest::default()
    };
    let t0 = Instant::now();
    let (g, _) = mesh_request(&m.list, &req).expect("adaptive 3d model");
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    let Mesh::D3(cm3) = g.into_exchange_mesh().expect("3D exchange mesh") else {
        panic!("expected 3D CellMesh");
    };
    let d = canonical_mixed_mesh_digest(&cm3);
    (digest_hex(d), cm3.points.len(), cm3.n_cells(), ms)
}

fn run_adapt3d_graded_box_case(grid: usize, h_min: f64, h_max: f64) -> (String, usize, usize, f64) {
    let init = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [grid, grid, grid]);
    let metric = move |p: &[f64; 3]| -> Sym<3> {
        let dx = p[0] - 0.5;
        let dy = p[1] - 0.5;
        let dz = p[2] - 0.5;
        let r = (dx * dx + dy * dy + dz * dz).sqrt();
        let t = (r / 0.75).clamp(0.0, 1.0);
        let hx = h_min + (h_max - h_min) * t;
        let hy = h_min * 1.15 + (h_max - h_min * 1.15) * t;
        let hz = h_min * 1.3 + (h_max - h_min * 1.3) * t;
        from_sizes(
            &[hx, hy, hz],
            &[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        )
    };
    let t0 = Instant::now();
    let out = adapt3(
        &init,
        &metric,
        &TopoOptions3::default(),
        &AdaptOptions3::default(),
    )
    .expect("adapt3 graded box");
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    out.mesh.check().expect("adapted mesh valid");
    let sm = simplex_from_adapt::<3>(&out.mesh);
    let Mesh::D3(cm3) = Mesh::from_solver_mesh(&sm).expect("3D CellMesh") else {
        panic!("expected 3D CellMesh");
    };
    let d = canonical_mixed_mesh_digest(&cm3);
    (digest_hex(d), cm3.points.len(), cm3.n_cells(), ms)
}

fn spawn_child(
    test_name: &str,
    mode_env: (&str, &str),
    nyx_threads: &str,
) -> (String, usize, usize, f64) {
    let exe = std::env::current_exe().expect("current_exe");
    let out = Command::new(&exe)
        .args(["--exact", test_name, "--nocapture"])
        .env(mode_env.0, mode_env.1)
        .env("NYX_THREADS", nyx_threads)
        .output()
        .expect("spawn child test");
    assert!(
        out.status.success(),
        "child {test_name} (NYX_THREADS={nyx_threads}) failed:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let line = stdout
        .lines()
        .find_map(|l| l.strip_prefix("MIS_RESULT="))
        .unwrap_or_else(|| panic!("missing MIS_RESULT in stdout:\n{stdout}"));
    let mut parts = line.split(',');
    let digest = parts.next().unwrap().to_string();
    let nv: usize = parts.next().unwrap().parse().unwrap();
    let nt: usize = parts.next().unwrap().parse().unwrap();
    let ms: f64 = parts.next().unwrap().parse().unwrap();
    (digest, nv, nt, ms)
}

#[test]
fn mis_parallel_cdt3d_nonperiodic_0ulp_1_2_4_8_threads() {
    let test_name = "mis_parallel_3d::mis_parallel_cdt3d_nonperiodic_0ulp_1_2_4_8_threads";
    if let Some(mode) = std::env::var_os("NYX_MIS_NONPER_CHILD") {
        if mode == "budget1" {
            femcore::par::set_active_budget(1);
        } else if mode == "budget4" {
            femcore::par::set_active_budget(4);
        }
        let (d, nv, nt, ms) = run_nonperiodic_cdt3d_case(0.36);
        println!("MIS_RESULT={d},{nv},{nt},{ms:.3}");
        return;
    }

    let r1 = spawn_child(test_name, ("NYX_MIS_NONPER_CHILD", "1"), "1");
    let r2 = spawn_child(test_name, ("NYX_MIS_NONPER_CHILD", "1"), "2");
    let r4 = spawn_child(test_name, ("NYX_MIS_NONPER_CHILD", "1"), "4");
    let r8 = spawn_child(test_name, ("NYX_MIS_NONPER_CHILD", "1"), "8");
    let rb1 = spawn_child(test_name, ("NYX_MIS_NONPER_CHILD", "budget1"), "4");
    let rb4 = spawn_child(test_name, ("NYX_MIS_NONPER_CHILD", "budget4"), "1");

    assert!(r1.2 >= 15_000, "expected >= 15k tets, got {}", r1.2);
    assert_eq!(r1.0, r2.0, "0 ULP mismatch 1 vs 2 threads");
    assert_eq!(r1.0, r4.0, "0 ULP mismatch 1 vs 4 threads");
    assert_eq!(r1.0, r8.0, "0 ULP mismatch 1 vs 8 threads");
    assert_eq!(r1.0, rb1.0, "0 ULP mismatch budget=1 vs 1 thread");
    assert_eq!(r1.0, rb4.0, "0 ULP mismatch budget=4 vs 1 thread");
    assert_eq!((r1.1, r1.2), (r4.1, r4.2));
}

#[test]
fn mis_parallel_cdt3d_periodic_0ulp_1_2_4_8_threads() {
    let test_name = "mis_parallel_3d::mis_parallel_cdt3d_periodic_0ulp_1_2_4_8_threads";
    if std::env::var_os("NYX_MIS_PER_CHILD").is_some() {
        let (d, nv, nt, ms) = run_periodic_cdt3d_case(0.24);
        println!("MIS_RESULT={d},{nv},{nt},{ms:.3}");
        return;
    }

    let r1 = spawn_child(test_name, ("NYX_MIS_PER_CHILD", "1"), "1");
    let r2 = spawn_child(test_name, ("NYX_MIS_PER_CHILD", "1"), "2");
    let r4 = spawn_child(test_name, ("NYX_MIS_PER_CHILD", "1"), "4");
    let r8 = spawn_child(test_name, ("NYX_MIS_PER_CHILD", "1"), "8");

    assert!(r1.2 >= 5_000, "expected >= 5k periodic tets, got {}", r1.2);
    assert_eq!(r1.0, r2.0, "0 ULP mismatch periodic 1 vs 2 threads");
    assert_eq!(r1.0, r4.0, "0 ULP mismatch periodic 1 vs 4 threads");
    assert_eq!(r1.0, r8.0, "0 ULP mismatch periodic 1 vs 8 threads");
    assert_eq!((r1.1, r1.2), (r8.1, r8.2));
}

#[test]
fn mis_parallel_adapt3d_0ulp_1_2_4_8_threads() {
    let test_name = "mis_parallel_3d::mis_parallel_adapt3d_0ulp_1_2_4_8_threads";
    if let Some(mode) = std::env::var_os("NYX_MIS_ADAPT_CHILD") {
        let (d, nv, nt, ms) = if mode == "model" {
            run_adapt3d_model_case(0.32)
        } else {
            run_adapt3d_graded_box_case(4, 0.08, 0.14)
        };
        println!("MIS_RESULT={d},{nv},{nt},{ms:.3}");
        return;
    }

    for mode in ["model", "graded"] {
        let r1 = spawn_child(test_name, ("NYX_MIS_ADAPT_CHILD", mode), "1");
        let r2 = spawn_child(test_name, ("NYX_MIS_ADAPT_CHILD", mode), "2");
        let r4 = spawn_child(test_name, ("NYX_MIS_ADAPT_CHILD", mode), "4");
        let r8 = spawn_child(test_name, ("NYX_MIS_ADAPT_CHILD", mode), "8");
        assert!(
            r1.2 >= 2_000,
            "expected >= 2k adapted tets ({mode}), got {}",
            r1.2
        );
        assert_eq!(r1.0, r2.0, "0 ULP mismatch adapt3d ({mode}) 1 vs 2 threads");
        assert_eq!(r1.0, r4.0, "0 ULP mismatch adapt3d ({mode}) 1 vs 4 threads");
        assert_eq!(r1.0, r8.0, "0 ULP mismatch adapt3d ({mode}) 1 vs 8 threads");
    }
}

fn assert_parallel_speedup(test_name: &str, label: &str, child_kind: &str, min_tets: usize) {
    const MAX_ATTEMPTS: usize = 3;
    let mut last_t1 = 0.0;
    let mut last_t4 = 0.0;
    for attempt in 0..MAX_ATTEMPTS {
        if attempt > 0 {
            // Brief backoff when parallel `cargo test` siblings oversubscribe CPU cores.
            std::thread::sleep(std::time::Duration::from_secs(1));
        }
        let r1 = spawn_child(test_name, ("NYX_MIS_BENCH_CHILD", child_kind), "1");
        let r4 = spawn_child(test_name, ("NYX_MIS_BENCH_CHILD", child_kind), "4");
        assert_eq!(
            r1.0, r4.0,
            "heavy {label} benchmark 0 ULP mismatch 1 vs 4 threads"
        );
        assert!(
            r1.2 >= min_tets,
            "expected heavy {label} >= {min_tets} tets, got {}",
            r1.2
        );
        let speedup = r1.3 / r4.3;
        eprintln!(
            "mis_parallel_bench {label}: verts={}, tets={}, t1={:.2}ms, t4={:.2}ms, speedup={:.2}x (attempt {})",
            r1.1,
            r1.2,
            r1.3,
            r4.3,
            speedup,
            attempt + 1
        );
        last_t1 = r1.3;
        last_t4 = r4.3;
        if r4.3 < r1.3 {
            return;
        }
    }
    panic!(
        "expected {label} 4-thread speedup over 1 thread after {MAX_ATTEMPTS} attempts (t1={last_t1:.2}ms, t4={last_t4:.2}ms)"
    );
}

#[test]
fn mis_parallel_3d_speedup_benchmark_1_vs_4_threads() {
    if cfg!(debug_assertions) {
        return;
    }
    let test_name = "mis_parallel_3d::mis_parallel_3d_speedup_benchmark_1_vs_4_threads";
    if let Some(kind) = std::env::var_os("NYX_MIS_BENCH_CHILD") {
        let (d, nv, nt, ms) = if kind == "cdt3d" {
            run_nonperiodic_cdt3d_case(0.24)
        } else {
            run_adapt3d_graded_box_case(6, 0.036, 0.056)
        };
        println!("MIS_RESULT={d},{nv},{nt},{ms:.3}");
        return;
    }

    assert_parallel_speedup(test_name, "cdt3d", "cdt3d", 50_000);
    assert_parallel_speedup(test_name, "adapt3d", "adapt3d", 40_000);
}
