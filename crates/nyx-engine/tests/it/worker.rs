// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Solving in a worker process (productivity plan P4, ADR 86): the numbers are those of the same solve in this process, to the bit, over the
//! examples and a coupled chain; the stage log of the child is the job's log; a cancel kills the child at once; the library and the mesh the
//! child used are the parent's; what cannot be isolated says so. The crash of a worker is in `worker_crash.rs` (it sets an environment variable,
//! so it is a test binary of its own).

use nyx_engine::{Engine, JobState, MeshSettings, MeshedModel, Mesher};
use nyx_physics::{Error, SolveResult};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::{Duration, Instant};

fn example(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(format!("{name}.nyx.json"))
        .to_string_lossy()
        .into_owned()
}

fn worker() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_nyx-worker"))
}

fn open(name: &str) -> Engine {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example(name) })).unwrap_or_else(|err| panic!("{name}: {err}"));
    e.set_worker(worker(), false);
    e
}

/// Everything of a result that is a number or a name (not the seconds it took, not the log, which carries timings).
fn same_numbers(a: &SolveResult, b: &SolveResult, what: &str) {
    assert_eq!(a.physics, b.physics, "{what}");
    assert_eq!(a.study, b.study, "{what}");
    assert_eq!(a.dofs, b.dofs, "{what}: unknowns");
    assert_eq!(a.scalars, b.scalars, "{what}: scalars");
    assert_eq!(a.solutions, b.solutions, "{what}: solutions (fields, eigenvalues)");
}

/// Solves `name` in this process and in a worker and compares every physics of the chain.
fn compare(name: &str, physics: Option<Value>) -> usize {
    let mut args_here = json!({ "isolate": false });
    let mut args_there = json!({ "isolate": true });
    if let Some(p) = physics {
        args_here["physics"] = p.clone();
        args_there["physics"] = p;
    }
    let mut here = open(name);
    here.call("solve_run", &args_here).unwrap_or_else(|e| panic!("{name} in process: {e}"));
    let mut there = open(name);
    let reply = there.call("solve_run", &args_there).unwrap_or_else(|e| panic!("{name} in a worker: {e}"));
    assert!(reply["worker"].is_object(), "{name}: the reply says a worker ran it: {reply}");
    let mut n = 0;
    for spec in here.project().physics.clone() {
        let Some((a, _)) = here.result(&spec.physics) else { continue };
        let (b, stale) = there
            .result(&spec.physics)
            .unwrap_or_else(|| panic!("{name}: the worker's run has no result for {}", spec.physics));
        assert!(!stale, "{name}: {} is current", spec.physics);
        same_numbers(a, b, &format!("{name} {}", spec.physics));
        n += 1;
    }
    assert!(n > 0, "{name}: something was solved");
    // the mesh of the parent is the mesh the results are on
    assert_eq!(here.model().unwrap().solver_mesh().n_cells(), there.model().unwrap().solver_mesh().n_cells());
    n
}

#[test]
fn a_worker_gives_the_numbers_of_the_same_solve_in_this_process_to_the_bit() {
    compare("01_capacitor", None);
    compare("02_cantilever", None);
    compare("06_wr90_waveguide", None);
    compare("15_soi_wire", None);
}

#[test]
fn a_coupled_chain_in_a_worker_equals_the_chain_in_this_process() {
    assert_eq!(
        compare("04_thermal_bar", Some(json!(["dfs", "sms"]))),
        2,
        "both physics of the chain were solved and compared"
    );
}

#[test]
fn the_stage_log_of_the_worker_is_the_log_of_the_job_and_the_run_says_how_much_memory_it_used() {
    let mut e = open("14_box_cavity");
    let id = e.call("solve_run", &json!({ "isolate": true, "wait": false })).unwrap()["job"].as_u64().unwrap();
    // while it runs the job reports the worker's stage
    let start = Instant::now();
    let mut stage = String::new();
    while start.elapsed() < Duration::from_secs(60) {
        let info = e.jobs().info(id).unwrap();
        if !info.stage.is_empty() && info.state == JobState::Running {
            stage = info.stage;
            break;
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    assert!(!stage.is_empty(), "the job shows the stage of the worker while it runs");
    let reply = e.wait(id).unwrap();
    let w = &reply["worker"];
    assert!(w["peak_working_set"].as_u64().unwrap_or(0) > 10_000_000, "the worker reports its peak memory: {reply}");
    let log = e.call("queue_get", &json!({ "id": id })).unwrap()["log"].to_string();
    assert!(log.contains("worker process: peak memory"), "{log}");
    let full = e.jobs().log(id);
    assert!(full.len() > 2, "the worker stages are in the log: {full:?}");
}

#[test]
fn a_cancel_kills_the_worker_at_once_whatever_stage_it_is_in() {
    // 39k unknowns: the shifted matrix takes seconds to factorise, and an in-process cancel waits for it
    let mut e = open("14_box_cavity");
    e.call("set_mesh", &json!({ "h": 0.0028 })).unwrap();
    let id = e.call("solve_run", &json!({ "isolate": true, "wait": false })).unwrap()["job"].as_u64().unwrap();
    let start = Instant::now();
    while !e.jobs().info(id).unwrap().stage.contains("factorising the shifted")
        && start.elapsed() < Duration::from_secs(60)
    {
        std::thread::sleep(Duration::from_millis(5));
    }
    assert!(
        e.jobs().info(id).unwrap().stage.contains("factorising the shifted"),
        "the worker reached the factorisation"
    );
    let asked = Instant::now();
    assert!(e.jobs().cancel(id));
    let err = e.wait(id).unwrap_err();
    assert!(matches!(err, Error::Cancelled), "{err}");
    // an in-process cancel would wait for the factorisation to end; a kill does not
    let limit_ms = if std::env::var_os("CI").is_some() { 2000 } else { 500 };
    assert!(
        asked.elapsed() < Duration::from_millis(limit_ms),
        "stopped after {:?} (limit {limit_ms}ms)",
        asked.elapsed()
    );
    assert_eq!(e.jobs().info(id).unwrap().state, JobState::Cancelled);
    // the engine goes on: the next solve runs
    e.call("solve_run", &json!({ "isolate": false, "physics": "ems" })).unwrap();
}

#[test]
fn what_cannot_be_isolated_says_so() {
    // no worker set
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("02_cantilever") })).unwrap();
    let err = e.call("solve_run", &json!({ "isolate": true })).unwrap_err().to_string();
    assert!(err.contains("no worker") || err.contains("has none"), "{err}");
    // an engine with a mesher of its own
    struct Plain(nyx_engine::FemcoreMesher);
    impl Mesher for Plain {
        fn mesh(
            &self,
            g: &geom::model::FeatureList,
            s: &MeshSettings,
            z: Option<&nyx_physics::Sizing>,
        ) -> Result<MeshedModel, Error> {
            self.0.mesh(g, s, z)
        }
    }
    let mut e = open("02_cantilever");
    e.set_mesher(Arc::new(Plain(nyx_engine::FemcoreMesher)));
    let err = e.call("solve_run", &json!({ "isolate": true })).unwrap_err().to_string();
    assert!(err.contains("registry or mesher"), "{err}");
    // a worker program that is not there: the solve fails with a reason and the engine is intact
    let mut e = open("02_cantilever");
    e.set_worker(PathBuf::from("no-such-worker-program"), false);
    let err = e.call("solve_run", &json!({ "isolate": true })).unwrap_err().to_string();
    assert!(err.contains("could not start the worker"), "{err}");
    e.call("solve_run", &json!({})).unwrap();
}

#[test]
fn a_worker_by_default_isolates_every_solve_unless_it_says_not() {
    // 1. Small allowlisted problem (`h = 0.05`, ~1,300 DOFs <= LOCAL_FAST_PATH_MAX_DOFS) uses the local
    // fast-path by default, while explicit `isolate: true` still runs in a worker and `isolate: false` stays in-process.
    let mut small = Engine::new();
    small.call("project_open", &json!({ "path": example("01_capacitor") })).unwrap();
    small.call("set_mesh", &json!({ "h": 0.05 })).unwrap();
    small.set_worker(worker(), true);
    let small_reply = small.call("solve_run", &json!({})).unwrap();
    assert!(small_reply["worker"].is_null(), "small allowlisted solve should use local fast-path: {small_reply}");
    assert!(small.call("solve_run", &json!({ "isolate": true })).unwrap()["worker"].is_object());
    assert!(small.call("solve_run", &json!({ "isolate": false })).unwrap()["worker"].is_null());

    // 2. Above LOCAL_FAST_PATH_MAX_DOFS (default 01_capacitor at h = 0.025 has 5,005 DOFs > 5,000),
    // default-isolated mode automatically spawns nyx-worker.
    let mut large = Engine::new();
    large.call("project_open", &json!({ "path": example("01_capacitor") })).unwrap();
    large.set_worker(worker(), true);
    let large_reply = large.call("solve_run", &json!({})).unwrap();
    assert!(large_reply["worker"].is_object(), "large problem should isolate by default: {large_reply}");

    // 3. `lock_worker_isolation()` disables the local fast-path even on small meshes.
    let mut locked = Engine::new();
    locked.call("project_open", &json!({ "path": example("01_capacitor") })).unwrap();
    locked.call("set_mesh", &json!({ "h": 0.05 })).unwrap();
    locked.set_worker(worker(), true);
    locked.lock_worker_isolation();
    assert!(locked.call("solve_run", &json!({})).unwrap()["worker"].is_object());
}

#[test]
fn the_materials_a_worker_is_given_read_back_to_the_same_library() {
    // the library a worker rebuilds from text is the library of the parent, material by material (a loss here would be a different number)
    let e = Engine::new();
    let lib = e.library().unwrap();
    let texts = nyx_engine::worker::material_texts(&lib);
    let back = femcore::material::Library::default().with_texts(&texts).unwrap();
    assert_eq!(lib.names(), back.names());
    for n in lib.names() {
        assert_eq!(lib.get(&n).unwrap().to_toml(), back.get(&n).unwrap().to_toml(), "{n}");
        assert_eq!(format!("{:?}", lib.get(&n).unwrap()), format!("{:?}", back.get(&n).unwrap()), "{n}");
    }
    assert!(lib.len() > 3, "the library was found ({} materials)", lib.len());
}

#[test]
fn sweep_points_can_run_in_workers_with_the_numbers_of_in_process_points() {
    let run = |isolate: bool| -> Value {
        let mut e = open("15_soi_wire");
        let id = e
            .call(
                "sweep_run",
                &json!({ "series": { "cmd": "set_param", "args": { "name": "w" }, "field": "value", "values": [4.5e-7, 5.5e-7] }, "isolate": isolate }),
            );
        let _ = id.expect("sweep starts");
        let t = e.call("sweep_table", &json!({ "sweep": 1, "wait_s": 120.0 })).unwrap();
        t["points"].clone()
    };
    let (a, b) = (run(false), run(true));
    let strip = |v: &Value| -> Vec<Value> {
        v.as_array()
            .unwrap()
            .iter()
            .map(|r| json!({ "numbers": r["numbers"], "unknowns": r["unknowns"], "state": r["state"] }))
            .collect()
    };
    assert_eq!(strip(&a), strip(&b));
    assert!(strip(&b).iter().all(|r| r["state"] == "done"), "{b}");
}

fn build_100k_tet_dfs_engine() -> Engine {
    let mut e = Engine::new();
    let mut call = |cmd: &str, args: Value| e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}: {err}"));
    // Unit cube with lattice h = 0.042 produces > 100,000 tetrahedra cleanly and solves P1 electrostatics in < 0.5 s
    call("project_new", json!({ "title": "qcap_100k_tets", "dim": 3, "h": 0.042 }));
    call("add_box", json!({ "name": "diel", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }));
    call("add_box", json!({ "name": "pad", "min": [0.35, 0.35, 0.45], "max": [0.65, 0.65, 0.55] }));
    call(
        "add_overlay",
        json!({
            "name": "ov",
            "regions": [
                { "name": "substrate", "input": "diel", "kind": "Material" },
                { "name": "pad", "input": "pad", "kind": "Hole" }
            ]
        }),
    );
    call("add_physics", json!({ "physics": "dfs", "study": "electrostatic", "order": 1 }));
    call("set_material", json!({ "physics": "dfs", "region": "substrate", "material": { "eps_r": 11.45 } }));
    call(
        "add_condition",
        json!({
            "physics": "dfs",
            "on": "outer & in_box([0.30, 0.30, 0.40], [0.70, 0.70, 0.60])",
            "kind": "terminal",
            "params": { "name": "pad" }
        }),
    );
    call(
        "add_condition",
        json!({
            "physics": "dfs",
            "on": "outer - in_box([0.30, 0.30, 0.40], [0.70, 0.70, 0.60])",
            "kind": "ground",
            "params": {}
        }),
    );
    call("set_physics_params", json!({ "physics": "dfs", "params": { "solver": "iterative", "tol": 1.0e-10 } }));
    e.set_worker(worker(), false);
    e
}

#[test]
fn isolated_worker_save_fields_false_runs_post_analyses_and_keeps_100k_tet_results_h5_under_256_kib() {
    // 1. Upfront validation rejects non-read-only or malformed post_analyses before meshing/solving
    let mut bad_eng = open("01_capacitor");
    for bad_pa in [
        json!([{ "cmd": "set_param", "args": { "name": "d", "value": 1e-3 } }]),
        json!([{ "cmd": "solve_run", "args": {} }]),
        json!([{ "analysis": "no_such_analysis" }]),
        json!([{ "analysis": "capacitance_matrix", "cmd": "integrate" }]),
        json!([{}]),
    ] {
        assert!(
            bad_eng
                .call("solve_run", &json!({ "isolate": true, "save_fields": false, "post_analyses": bad_pa }))
                .is_err(),
            "expected upfront rejection for invalid post_analyses {bad_pa}"
        );
    }

    // 2. >100k-tet 3D solve in isolated worker + workspace store with save_fields: false + both shorthand & cmd post_analyses
    let ws = std::env::temp_dir().join(format!("nyx-worker-sf-false-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&ws);

    let post_reqs = json!([
        { "analysis": "capacitance_matrix", "label": "cap_shorthand" },
        { "cmd": "analyse", "args": { "analysis": "capacitance_matrix", "physics": "dfs" }, "label": "cap_cmd" },
        { "cmd": "integrate", "args": { "expr": "eps_r * (Ex*Ex + Ey*Ey + Ez*Ez)" }, "label": "field_energy" }
    ]);

    let mut iso = build_100k_tet_dfs_engine();
    iso.set_workspace(ws.clone(), true);
    let reply_iso = iso
        .call(
            "solve_run",
            &json!({
                "isolate": true,
                "save_fields": false,
                "store_fields": "scalars",
                "post_analyses": post_reqs,
            }),
        )
        .unwrap();

    let n_tets = iso.model().unwrap().mesh().n_cells();
    assert!(n_tets >= 100_000, "expected >= 100,000 tets for large-mesh size check, got {n_tets}");
    assert_eq!(reply_iso["fields_saved"], json!(false), "{reply_iso}");
    assert!(reply_iso["worker"].is_object(), "{reply_iso}");

    let pa_iso = reply_iso["post_analyses"].as_array().expect("post_analyses surfaced in reply");
    assert_eq!(pa_iso.len(), 3, "{reply_iso}");
    assert_eq!(pa_iso[0]["label"], json!("cap_shorthand"));
    assert_eq!(pa_iso[0]["analysis"], json!("capacitance_matrix"));
    assert_eq!(pa_iso[1]["label"], json!("cap_cmd"));
    assert_eq!(pa_iso[0]["maxwell_matrix_F"], pa_iso[1]["maxwell_matrix_F"]);
    assert_eq!(pa_iso[2]["label"], json!("field_energy"));
    assert!(pa_iso[2]["value"].as_f64().unwrap() > 0.0, "{pa_iso:?}");

    // Verify stored result stripped fields while keeping scalars and solution values
    let res_iso = {
        let (r, stale_iso) = iso.result("dfs").unwrap();
        assert!(!stale_iso);
        r.clone()
    };
    assert!(!res_iso.scalars.is_empty());
    assert!(res_iso.solutions.iter().all(|s| s.fields.is_empty() && s.cell_fields.is_empty()));

    // Verify recorded run's blobs/<rid>.h5 is < 256 KiB and results.xdmf was skipped!
    let runs = iso.call("store_runs", &json!({})).unwrap();
    let artifacts = runs[0]["artifacts"].as_array().unwrap();
    assert!(
        !artifacts.iter().any(|a| a["path"].as_str().unwrap().ends_with(".xdmf")),
        "xdmf::write must be skipped: {artifacts:?}"
    );
    let h5_art = artifacts
        .iter()
        .find(|a| a["path"].as_str().is_some_and(|p| p.starts_with("blobs/") && p.ends_with(".h5")))
        .expect("blobs/<rid>.h5 artifact");
    let h5_bytes = h5_art["bytes"].as_u64().unwrap();
    assert!(h5_bytes > 0 && h5_bytes < 256 * 1024, "100k+ tet results.h5 must be < 256 KiB, got {h5_bytes} B");

    // Also verify direct worker job folder produces < 256 KiB results.h5
    let job_dir = ws.join("direct_worker_job");
    std::fs::create_dir_all(&job_dir).unwrap();
    let lib = iso.library().unwrap();
    std::fs::write(job_dir.join("project.nyx.json"), iso.project().to_json()).unwrap();
    std::fs::write(
        job_dir.join("job.json"),
        json!({
            "targets": ["dfs"],
            "materials": nyx_engine::worker::material_texts(&lib),
            "warm": false,
            "save_fields": false,
            "post_analyses": post_reqs,
        })
        .to_string(),
    )
    .unwrap();
    let mut child = std::process::Command::new(worker())
        .arg("--job")
        .arg(&job_dir)
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    let _stdin = child.stdin.take();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success(), "direct nyx-worker failed: {}", String::from_utf8_lossy(&out.stderr));
    let worker_h5_bytes = nyx_engine::h5io::file_bytes(&job_dir.join("results.h5"));
    assert!(
        worker_h5_bytes > 0 && worker_h5_bytes < 256 * 1024,
        "worker results.h5 for {n_tets} tets must be < 256 KiB, got {worker_h5_bytes} B"
    );
    assert!(job_dir.join("post_analyses.json").exists());

    // 3. In-process path (`isolate: false`) with `save_fields: false` behaves identically!
    let mut inproc = build_100k_tet_dfs_engine();
    let reply_inproc = inproc
        .call(
            "solve_run",
            &json!({
                "isolate": false,
                "save_fields": false,
                "post_analyses": post_reqs,
            }),
        )
        .unwrap();
    assert_eq!(reply_inproc["fields_saved"], json!(false));
    let pa_inproc = reply_inproc["post_analyses"].as_array().unwrap();
    assert_eq!(pa_inproc[0]["maxwell_matrix_F"], pa_iso[0]["maxwell_matrix_F"]);
    assert_eq!(pa_inproc[2]["value"], pa_iso[2]["value"]);
    let (res_inproc, _) = inproc.result("dfs").unwrap();
    same_numbers(&res_iso, res_inproc, "isolated vs in-process save_fields=false");

    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn per_physics_mesh_solves_when_isolation_is_locked() {
    let mut here = open("04_thermal_bar");
    let fine_h = here.project().mesh.h * 0.5;
    here.call("set_mesh", &json!({ "physics": "sms", "h": fine_h })).unwrap();
    here.call("solve_run", &json!({ "isolate": false, "physics": ["dfs", "sms"] })).unwrap();

    let mut locked = open("04_thermal_bar");
    locked.call("set_mesh", &json!({ "physics": "sms", "h": fine_h })).unwrap();
    locked.lock_worker_isolation();
    let reply = locked.call("solve_run", &json!({ "isolate": true, "physics": ["dfs", "sms"] })).unwrap();
    assert!(reply["worker"].is_object(), "expected worker execution under isolate_locked: {reply}");

    let sms_cells_here = here.result_model("sms").unwrap().mesh().n_cells();
    let sms_cells_locked = locked.result_model("sms").unwrap().mesh().n_cells();
    let main_cells_locked = locked.model().unwrap().mesh().n_cells();
    assert_eq!(sms_cells_here, sms_cells_locked);
    assert!(
        sms_cells_locked > main_cells_locked,
        "sms own mesh ({sms_cells_locked}) should be finer than main ({main_cells_locked})"
    );

    for code in ["dfs", "sms"] {
        let (a, stale_a) = here.result(code).unwrap();
        let (b, stale_b) = locked.result(code).unwrap();
        assert!(!stale_a && !stale_b);
        same_numbers(a, b, code);
    }

    // Also verify minimal material closure omits unused bundled materials while keeping project overrides and extends ancestors.
    let mut mat_eng = open("15_soi_wire");
    let lib = mat_eng.library().unwrap();
    let closure = nyx_engine::worker::material_texts_for_project(mat_eng.project(), &lib);
    assert!(!closure.is_empty());
    assert!(
        closure.len() < lib.len(),
        "expected minimal material closure ({}) < full library ({})",
        closure.len(),
        lib.len()
    );
    mat_eng.call("add_material", &json!({ "name": "custom_si", "toml": "extends = \"silicon\"\n[thermal]\nconductivity = \"111 W/(m*K)\"\n" })).unwrap();
    let custom_lib = mat_eng.library().unwrap();
    let custom_closure = nyx_engine::worker::material_texts_for_project(mat_eng.project(), &custom_lib);
    assert!(custom_closure.contains_key("custom_si") && custom_closure.contains_key("silicon"), "{custom_closure:?}");
    assert!(custom_closure.len() < custom_lib.len());
}

#[test]
fn workspace_tmp_jobs_stages_worker_h5_on_same_fs_and_cleans_up() {
    let ws = std::env::temp_dir().join(format!("nyx-worker-tmp-jobs-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&ws);

    let mut e = open("01_capacitor");
    e.set_workspace(ws.clone(), true);
    let reply = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert!(reply["worker"].is_object(), "expected worker execution: {reply}");

    let tmp_jobs = ws.join(".tmp-jobs");
    assert!(tmp_jobs.is_dir(), "expected private .tmp-jobs under workspace at {}", tmp_jobs.display());
    let leftovers: Vec<_> = std::fs::read_dir(&tmp_jobs).unwrap().collect();
    assert!(leftovers.is_empty(), "expected zero leftover staging dirs in .tmp-jobs, found {}", leftovers.len());

    let runs = e.call("store_runs", &json!({})).unwrap();
    let artifacts = runs[0]["artifacts"].as_array().unwrap();
    assert!(
        artifacts.iter().any(|a| a["path"].as_str().is_some_and(|p| p.starts_with("blobs/") && p.ends_with(".h5"))),
        "expected recorded blobs/<rid>.h5 artifact: {artifacts:?}"
    );
    fn find_results_h5(dir: &std::path::Path) -> Option<PathBuf> {
        for ent in std::fs::read_dir(dir).ok()?.flatten() {
            let p = ent.path();
            if p.is_file() && p.extension().and_then(|e| e.to_str()) == Some("h5") {
                return Some(p);
            }
            if p.is_dir() {
                if let Some(found) = find_results_h5(&p) {
                    return Some(found);
                }
            }
        }
        None
    }
    let wf_dir = std::fs::read_dir(ws.join("workflows"))
        .unwrap()
        .filter_map(|ent| ent.ok().map(|x| x.path()))
        .find(|p| p.is_dir())
        .expect("workflow folder created in workspace/workflows");
    let h5_path = find_results_h5(&wf_dir).expect("expected stored blobs/<rid>.h5 under workflow folder");
    assert!(h5_path.is_file(), "expected stored results.h5 at {}", h5_path.display());

    let mut reader = Engine::new();
    reader.call("open_results", &json!({ "path": h5_path.to_str().unwrap() })).unwrap();
    let (res_here, _) = e.result("dfs").unwrap();
    let (res_read, _) = reader.result("dfs").unwrap();
    same_numbers(res_here, res_read, "placed worker results.h5 round-trip");

    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn persistent_worker_loop_reuses_process_across_consecutive_isolated_solves() {
    let mut e = open("15_soi_wire");
    let r1 = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert_eq!(r1["worker"]["reused"], json!(false), "{r1}");
    let pid1 = r1["worker"]["pid"].as_u64().expect("worker.pid on first solve");

    e.call("set_param", &json!({ "name": "w", "value": 5.2e-7 })).unwrap();
    let r2 = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert_eq!(r2["worker"]["reused"], json!(true), "{r2}");
    assert_eq!(r2["worker"]["pid"].as_u64(), Some(pid1), "{r2}");

    let mut inproc = open("15_soi_wire");
    inproc.call("set_param", &json!({ "name": "w", "value": 5.2e-7 })).unwrap();
    inproc.call("solve_run", &json!({ "isolate": false })).unwrap();

    let (a, stale_a) = inproc.result("ems").unwrap();
    let (b, stale_b) = e.result("ems").unwrap();
    assert!(!stale_a && !stale_b);
    same_numbers(a, b, "persistent worker bit-exactness on 15_soi_wire");
}

#[test]
fn cancel_kills_persistent_worker_and_respawns_for_next_job() {
    let mut e = open("14_box_cavity");
    e.call("set_mesh", &json!({ "h": 0.008, "sweep": [{ "domain_offset": 0, "n": 3, "thickness": 0.03 }] })).unwrap();
    let warm = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert_eq!(warm["worker"]["reused"], json!(false), "{warm}");
    let pid1 = warm["worker"]["pid"].as_u64().expect("warm worker pid");

    e.call("set_mesh", &json!({ "h": 0.003, "sweep": [{ "domain_offset": 0, "n": 8, "thickness": 0.03 }] })).unwrap();
    let id = e.call("solve_run", &json!({ "isolate": true, "wait": false })).unwrap()["job"].as_u64().unwrap();
    let started = Instant::now();
    while e.jobs().info(id).is_some_and(|i| !i.stage.starts_with("solving ") && i.state == JobState::Running) {
        assert!(started.elapsed() < Duration::from_secs(30), "the isolated solve never entered solving stage");
        std::thread::sleep(Duration::from_millis(2));
    }
    let info = e.jobs().info(id).unwrap();
    assert_eq!(info.state, JobState::Running, "solve finished before cancel could fire (stage: {})", info.stage);
    assert!(info.stage.starts_with("solving "), "expected worker solving stage before cancel, got '{}'", info.stage);
    assert!(e.jobs().cancel(id));
    let asked = Instant::now();
    let err = e.wait(id).unwrap_err();
    let cancel_elapsed = asked.elapsed();
    assert_eq!(err.code(), "cancelled", "{err}");
    let limit_ms = if std::env::var_os("CI").is_some() { 2000 } else { 500 };
    assert!(
        cancel_elapsed < Duration::from_millis(limit_ms),
        "persistent worker kill on cancel took {:?} (limit {limit_ms}ms)",
        cancel_elapsed
    );

    e.call("set_mesh", &json!({ "h": 0.008, "sweep": [{ "domain_offset": 0, "n": 3, "thickness": 0.03 }] })).unwrap();
    let respawned = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert_eq!(respawned["worker"]["reused"], json!(false), "{respawned}");
    let pid2 = respawned["worker"]["pid"].as_u64().expect("respawned worker pid");
    assert_ne!(pid2, pid1, "cancelled worker must be replaced by a fresh process");
}

#[test]
fn isolated_sensitivity_and_optimize_match_in_process_and_preserve_store_checkpoint_and_topology() {
    // (a) sensitivity_run parity
    let sens_args = |isolate: bool| {
        json!({
            "physics": "ems",
            "objective": { "kind": "effective_index", "mode": 0 },
            "params": [{ "kind": "param_var", "name": "w" }],
            "isolate": isolate
        })
    };
    let mut s_inproc = open("15_soi_wire");
    let sens_in = s_inproc.call("sensitivity_run", &sens_args(false)).unwrap();
    let mut s_iso = open("15_soi_wire");
    let sens_out = s_iso.call("sensitivity_run", &sens_args(true)).unwrap();
    assert!(sens_out["worker"]["pid"].as_u64().is_some(), "{sens_out}");
    let obj_in = sens_in["objective"].as_f64().unwrap();
    let obj_out = sens_out["objective"].as_f64().unwrap();
    let grad_in = sens_in["flat_gradient"][0].as_f64().unwrap();
    let grad_out = sens_out["flat_gradient"][0].as_f64().unwrap();
    assert!((obj_in - obj_out).abs() < 1e-12, "sensitivity objective mismatch: {obj_in} vs {obj_out}");
    assert!((grad_in - grad_out).abs() < 1e-12, "sensitivity gradient mismatch: {grad_in} vs {grad_out}");

    // (b) optimize_run parity + wait=false + job_wait + StoreLink + checkpoint_path
    let ws = std::env::temp_dir().join(format!("nyx-worker-opt-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&ws);
    std::fs::create_dir_all(&ws).unwrap();
    let ckpt_path = ws.join("opt_checkpoint.json");

    let mut o_inproc = open("15_soi_wire");
    let opt_in = o_inproc
        .call(
            "optimize_run",
            &json!({
                "physics": "ems",
                "algorithm": "lbfgs",
                "max_iters": 3,
                "objective": { "kind": "effective_index", "mode": 0, "target_neff": 2.45 },
                "params": [{ "kind": "param_var", "name": "w", "min": 3e-7, "max": 7e-7 }],
                "isolate": false
            }),
        )
        .unwrap();

    let mut o_iso = open("15_soi_wire");
    o_iso.call("store_save", &json!({ "workspace": ws.to_str().unwrap() })).unwrap();
    let started = o_iso
        .call(
            "optimize_run",
            &json!({
                "physics": "ems",
                "algorithm": "lbfgs",
                "max_iters": 3,
                "objective": { "kind": "effective_index", "mode": 0, "target_neff": 2.45 },
                "params": [{ "kind": "param_var", "name": "w", "min": 3e-7, "max": 7e-7 }],
                "checkpoint_path": ckpt_path.to_str().unwrap(),
                "isolate": true,
                "wait": false
            }),
        )
        .unwrap();
    let job_id = started["job"].as_u64().expect("async optimize_run returns { job }");
    let opt_out = o_iso.call("job_wait", &json!({ "id": job_id })).unwrap();
    assert!(opt_out["worker"]["pid"].as_u64().is_some(), "{opt_out}");
    assert!(
        (opt_in["initial_objective"].as_f64().unwrap() - opt_out["initial_objective"].as_f64().unwrap()).abs() < 1e-12,
        "{opt_in} vs {opt_out}"
    );
    assert!(
        (opt_in["final_objective"].as_f64().unwrap() - opt_out["final_objective"].as_f64().unwrap()).abs() < 1e-12,
        "{opt_in} vs {opt_out}"
    );
    assert!(
        (opt_in["final_params"]["w"].as_f64().unwrap() - opt_out["final_params"]["w"].as_f64().unwrap()).abs() < 1e-12,
        "{opt_in} vs {opt_out}"
    );
    assert!(ckpt_path.is_file(), "checkpoint_path not written by parent Engine");
    let ckpt_json: Value = serde_json::from_str(&std::fs::read_to_string(&ckpt_path).unwrap()).unwrap();
    assert!(ckpt_json.is_object(), "{ckpt_json}");
    let runs = o_iso.call("store_runs", &json!({})).unwrap();
    let runs_arr = runs.as_array().expect("store_runs array");
    assert_eq!(runs_arr.len(), 1, "{runs}");
    assert_eq!(runs_arr[0]["status"], "ok", "{runs}");

    // (c) 2D topology_density MMA preserving topology_density CellField
    let topo_args = |isolate: bool, max_iters: u64| {
        json!({
            "physics": "sms",
            "algorithm": "mma",
            "max_iters": max_iters,
            "objective": { "kind": "compliance" },
            "params": [{
                "kind": "topology_density",
                "domain": "plate",
                "property": "E",
                "val_min": 2e8,
                "val_max": 2e11,
                "initial_density": 0.5,
                "filter_radius": 0.04,
                "simp_penalty": 3.0,
                "beta": 1.0,
                "eta": 0.5
            }],
            "constraints": [{ "kind": "volume_fraction", "max_fraction": 0.5, "param_index": 0 }],
            "isolate": isolate
        })
    };
    let mut t_inproc = open("02_cantilever");
    t_inproc.call("set_mesh", &json!({ "h": 0.05 })).unwrap();
    let t_in = t_inproc.call("optimize_run", &topo_args(false, 2)).unwrap();

    let mut t_iso = open("02_cantilever");
    t_iso.call("set_mesh", &json!({ "h": 0.05 })).unwrap();
    let t_out = t_iso.call("optimize_run", &topo_args(true, 2)).unwrap();
    assert!(t_out["worker"]["pid"].as_u64().is_some(), "{t_out}");
    assert!(
        (t_in["final_objective"].as_f64().unwrap() - t_out["final_objective"].as_f64().unwrap()).abs()
            <= 1e-10 * t_in["final_objective"].as_f64().unwrap().abs().max(1.0),
        "topology MMA objective mismatch: {t_in} vs {t_out}"
    );
    let cf_in = t_inproc.result("sms").unwrap().0.solutions[0]
        .cell_fields
        .iter()
        .find(|f| f.name == "topology_density")
        .expect("inproc topology_density CellField");
    let cf_out = t_iso.result("sms").unwrap().0.solutions[0]
        .cell_fields
        .iter()
        .find(|f| f.name == "topology_density")
        .expect("isolated topology_density CellField");
    assert_eq!(cf_in.re.len(), cf_out.re.len());
    for (a, b) in cf_in.re.iter().zip(&cf_out.re) {
        assert!((a - b).abs() < 1e-10, "topology_density CellField mismatch: {a} vs {b}");
    }

    // (d) job_cancel on isolated optimize_run
    let mut c_iso = open("02_cantilever");
    c_iso.call("set_mesh", &json!({ "h": 0.025 })).unwrap();
    let mut cancel_args = topo_args(true, 40);
    cancel_args["wait"] = json!(false);
    let cid = c_iso.call("optimize_run", &cancel_args).unwrap()["job"].as_u64().unwrap();
    let t_wait = Instant::now();
    while c_iso.jobs().info(cid).is_some_and(|i| i.stage.is_empty() && i.state == JobState::Running) {
        assert!(t_wait.elapsed() < Duration::from_secs(30), "optimize_run never entered Running stage");
        std::thread::sleep(Duration::from_millis(2));
    }
    std::thread::sleep(Duration::from_millis(60));
    assert_eq!(c_iso.jobs().info(cid).unwrap().state, JobState::Running);
    assert_eq!(c_iso.call("job_cancel", &json!({ "id": cid })).unwrap()["cancelled"], true);
    let cancel_err = c_iso.call("job_wait", &json!({ "id": cid })).unwrap_err();
    assert_eq!(cancel_err.code(), "cancelled", "{cancel_err}");

    let _ = std::fs::remove_dir_all(&ws);
}
