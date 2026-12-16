// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end acceptance tests for PR A1 (`WS-1.1`, `WS-1.2`, `WS-1.3`):
//! - `nyx-store` v2 flat workspace layout (`workflows/<slug>/`, deduplicated `specs/`, lazy `blobs/` and `history.jsonl`, zero automatic `.xdmf`)
//! - `open_or_create_workflow("sos-sweep")` multi-run deduplication & `.nyx` archive round-trip
//! - Decoupled `store_fields` (`none | scalars | fields`) vs RAM `save_fields`, worker `staged_h5` guard, persistence masks
//! - Pre-sweep disk estimator, `keep_fields_last` + `keep_fields_best_k` retention, `max_workspace_gb` downgrade/error quota

use femcore::optical::C0;
use geom::model::Model;
use nyx_engine::facade::store::archive::{export_bytes, import, inspect, ExportOptions, Limits};
use nyx_engine::facade::store::{ShareLevel, Workflow, WorkflowDir, FORMAT};
use nyx_engine::project::{MeshSettings, Project};
use nyx_engine::Engine;
use nyx_physics::{MaterialAssign, ProblemSpec};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

fn tmp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "nyx-store-v2-{tag}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0)
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn example(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(format!("{name}.nyx.json"))
        .to_string_lossy()
        .into_owned()
}

fn call(e: &mut Engine, cmd: &str, args: Value) -> Value {
    e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}: {err}"))
}

fn count_files_with_ext(root: &Path, ext: &str) -> usize {
    fn walk(dir: &Path, ext: &str, count: &mut usize) {
        let Ok(rd) = std::fs::read_dir(dir) else {
            return;
        };
        for ent in rd.flatten() {
            let p = ent.path();
            if p.is_dir() {
                walk(&p, ext, count);
            } else if p.extension().and_then(|e| e.to_str()) == Some(ext) {
                *count += 1;
            }
        }
    }
    let mut n = 0;
    walk(root, ext, &mut n);
    n
}

fn build_si_waveguide_ems_sms() -> Project {
    let (w_core, h_core) = (0.45e-6, 0.22e-6);
    let (w_clad, h_clad) = (1.60e-6, 1.10e-6);
    let mut m = Model::new_2d();
    let clad = m.rect("clad_r", (-0.5 * w_clad, -0.5 * h_clad), (0.5 * w_clad, 0.5 * h_clad));
    let core = m.rect("core_r", (-0.5 * w_core, -0.5 * h_core), (0.5 * w_core, 0.5 * h_core));
    m.overlay(&[("clad", clad), ("core", core)]);
    m.size("core_fine", geom::select::Selector::parse("region(core)").unwrap(), Some(0.05e-6.into()), None, None);

    let mut proj = Project::new("Si Optomechanical Waveguide", 2);
    proj.geometry = m.list;
    proj.materials.insert(
        "si_optomech".into(),
        r#"
format = 2
name = "si_optomech"
kind = "semiconductor"
point_group = "m-3m"
density = "2329 kg/m^3"

[elastic]
class = "cubic"
unit = "GPa"
c11 = 165.6
c12 = 63.9
c44 = 79.5

[dielectric]
eps_clamped = 11.7

[photoelastic]
wavelength = "1.55 um"
p11 = -0.094
p12 = 0.017
p44 = -0.051

[optical]
wavelength_unit = "um"
range = [1.2, 2.0]
model = "tabulated"
data = [[1.20, 3.4757], [1.55, 3.4757], [2.00, 3.4757]]
"#
        .trim()
        .into(),
    );
    proj.mesh = MeshSettings { h: 0.14e-6, ..Default::default() };
    proj.mesh_by_physics.insert(
        "sms".into(),
        MeshSettings { h: 0.055e-6, active_domains: Some(vec!["core".into()]), ..Default::default() },
    );

    let mut ems = ProblemSpec::new("ems", 2, "modes");
    ems.study.params = json!({
        "freq": C0 / 1.55e-6,
        "n_modes": 1,
        "n_target": 3.48
    });
    ems.materials.insert("core".into(), MaterialAssign::Named("si_optomech".into()));
    ems.materials.insert("clad".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));

    let mut sms = ProblemSpec::new("sms", 2, "eigenfrequency");
    sms.params = json!({ "plane": "strain" });
    sms.study.params = json!({ "n_modes": 6, "f_search": 9.37e9 });
    sms.materials.insert("core".into(), MaterialAssign::Named("si_optomech".into()));

    proj.physics = vec![sms, ems];
    proj.active = Some("ems".into());
    proj
}

#[test]
fn ws1_multi_run_open_or_create_workflow_5_scripts_and_archive_roundtrip() {
    let ws = tmp_dir("ws1-multi");
    let widths = [4.5e-7, 4.5e-7, 5.0e-7, 5.0e-7, 5.5e-7];
    let scripts = [
        ("s1.nys", "nyx.set_output(store_fields='none')\nnyx.solve_run()"),
        ("s1.nys", "nyx.set_output(store_fields='none')\nnyx.solve_run()"),
        ("s2.nys", "# second script\nnyx.set_output(store_fields='none')\nnyx.solve_run()"),
        ("s2.nys", "# second script\nnyx.set_output(store_fields='none')\nnyx.solve_run()"),
        ("s1.nys", "nyx.set_output(store_fields='none')\nnyx.solve_run()"),
    ];

    for (w, (sname, stext)) in widths.iter().zip(scripts.iter()) {
        let mut e = Engine::new();
        call(&mut e, "project_open", json!({ "path": example("15_soi_wire") }));
        call(&mut e, "set_param", json!({ "name": "w", "value": *w }));
        call(&mut e, "set_output", json!({ "store_fields": "none" }));
        e.set_script(Some(((*sname).into(), (*stext).into())));
        let saved = e.open_or_create_workflow(Some(ws.clone()), "sos-sweep").unwrap();
        let folder = PathBuf::from(saved["folder"].as_str().unwrap());
        assert_eq!(folder.file_name().and_then(|n| n.to_str()), Some("sos-sweep"));
        let ans = call(&mut e, "solve_run", json!({}));
        assert!(ans["run"]["id"].is_string(), "{ans}");
    }

    // Single workflow folder under <ws>/workflows/sos-sweep, single root .gitignore, zero nested .xdmf / blobs
    let workflows: Vec<_> = std::fs::read_dir(ws.join("workflows"))
        .unwrap()
        .filter_map(|e| e.ok().map(|x| x.path()))
        .filter(|p| p.is_dir())
        .collect();
    assert_eq!(workflows.len(), 1, "expected 1 workflow folder, got {workflows:?}");
    let wf_root = &workflows[0];
    assert_eq!(wf_root.file_name().and_then(|n| n.to_str()), Some("sos-sweep"));
    assert!(ws.join(".gitignore").is_file());
    assert!(!wf_root.join(".gitignore").exists());
    assert!(!wf_root.join("blobs").exists(), "blobs/ must remain absent under store_fields='none'");
    assert_eq!(count_files_with_ext(&ws, "xdmf"), 0);
    assert_eq!(count_files_with_ext(&ws, "h5"), 0);

    let wf_meta: Workflow =
        serde_json::from_str(&std::fs::read_to_string(wf_root.join("workflow.json")).unwrap()).unwrap();
    assert_eq!(wf_meta.nyx, FORMAT);
    assert!(wf_root.join("history.jsonl").is_file(), "3 unique versions create history.jsonl");

    // specs/ deduplicated to 3 specs (.nyx.json) and 2 unique scripts (script-*.nys)
    let specs_entries: Vec<_> = std::fs::read_dir(wf_root.join("specs"))
        .unwrap()
        .filter_map(|e| e.ok().map(|x| x.file_name().to_string_lossy().into_owned()))
        .collect();
    let json_specs = specs_entries.iter().filter(|n| n.ends_with(".nyx.json")).count();
    let script_specs = specs_entries.iter().filter(|n| n.starts_with("script-") && n.ends_with(".nys")).count();
    assert_eq!(json_specs, 3, "expected 3 deduplicated specs: {specs_entries:?}");
    assert_eq!(script_specs, 2, "expected 2 deduplicated scripts: {specs_entries:?}");

    let wf = WorkflowDir::open_with(wf_root, nyx_engine::store_link::card_of).unwrap();
    let (runs, bad) = wf.runs_all();
    assert_eq!(bad, 0);
    assert_eq!(runs.len(), 5);
    for r in &runs {
        assert_eq!(r.exp, "e1");
        assert!(r.script.as_deref().is_some_and(|s| s.starts_with("specs/script-") && s.ends_with(".nys")));
        assert!(r.error_budget_tier.is_some(), "error_budget_tier should be populated: {r:?}");
    }

    // Archive round-trip
    let nyx_bytes =
        export_bytes(&wf, &ExportOptions { level: ShareLevel::Results, only: None, strip_paths: true, exclude: &[] })
            .unwrap();
    let nyx_path = ws.join("sos-sweep.nyx");
    std::fs::write(&nyx_path, &nyx_bytes).unwrap();
    let info = inspect(&nyx_path, &Limits::default());
    assert!(info.intact && info.problems.is_empty(), "{:?}", info.problems);

    let inbox = ws.join("inbox");
    std::fs::create_dir_all(&inbox).unwrap();
    let imported = import(&nyx_path, &inbox, &Limits::default()).unwrap();
    let (imp_runs, imp_bad) = imported.runs_all();
    assert_eq!(imp_bad, 0);
    assert_eq!(imp_runs.len(), 5);

    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn ws2_ram_chain_ems_sms_optomechanics_under_store_fields_none() {
    let ws = tmp_dir("ws2-ram-chain");
    let mut e = Engine::new();
    e.set_project(build_si_waveguide_ems_sms());
    call(&mut e, "store_save", json!({ "workspace": ws.to_str().unwrap(), "workflow": "optomech-none" }));

    let ems_ans = call(&mut e, "solve_run", json!({ "physics": "ems", "store_fields": "none" }));
    assert!(ems_ans["run"]["id"].is_string(), "{ems_ans}");
    assert_ne!(ems_ans.get("fields_saved"), Some(&json!(false)), "RAM fields stay live");

    let sms_ans = call(&mut e, "solve_run", json!({ "physics": "sms", "store_fields": "none" }));
    assert!(sms_ans["run"]["id"].is_string(), "{sms_ans}");

    // Zero HDF5 blobs persisted on disk, yet full optomechanics coupling succeeds strictly from RAM.
    assert_eq!(count_files_with_ext(&ws, "h5"), 0, "expected 0 .h5 files under store_fields='none'");
    let sms_res = e.result("sms").unwrap().0.clone();
    let mut best_om = Value::Null;
    let mut best_g0 = -1.0_f64;
    for (idx, _) in sms_res.solutions.iter().enumerate() {
        let om = call(
            &mut e,
            "analyse",
            json!({
                "analysis": "optomechanics",
                "physics": "ems",
                "params": {
                    "optical_mode": 1,
                    "mechanical_mode": idx + 1,
                    "length_y_m": 1.0e-6,
                    "mechanical_physics": "sms"
                }
            }),
        );
        let g0 = om["g_0_hz"].as_f64().unwrap_or(0.0).abs();
        if g0 > best_g0 {
            best_g0 = g0;
            best_om = om;
        }
    }
    let g0 = best_om["g_0_hz"].as_f64().expect("g_0_hz finite");
    let meff = best_om["m_eff_kg"].as_f64().expect("m_eff_kg finite");
    assert!(g0.is_finite() && g0.abs() > 0.0, "expected non-zero optomechanical g_0_hz, got {best_om}");
    assert!(meff.is_finite() && meff > 0.0, "expected positive m_eff_kg, got {best_om}");

    let _ = std::fs::remove_dir_all(&ws);
}

#[cfg(feature = "hdf5")]
#[test]
fn ws2_worker_staged_h5_not_linked_under_scalars_and_preview_mesh_none() {
    let ws = tmp_dir("ws2-staged-guard");
    let worker = PathBuf::from(env!("CARGO_BIN_EXE_nyx-worker"));
    let mut e = Engine::new();
    e.set_worker(worker, false);
    call(&mut e, "project_open", json!({ "path": example("01_capacitor") }));
    call(&mut e, "store_save", json!({ "workspace": ws.to_str().unwrap(), "workflow": "staged-scalars" }));

    let reply = call(
        &mut e,
        "solve_run",
        json!({
            "isolate": true,
            "save_fields": true,
            "store_fields": "scalars",
            "post_analyses": [
                { "label": "field_energy", "cmd": "integrate", "args": { "expr": "eps_r * (Ex*Ex + Ez*Ez)" } }
            ]
        }),
    );
    assert!(reply["worker"].is_object(), "{reply}");
    let pa = reply["post_analyses"].as_array().expect("post_analyses");
    assert_eq!(pa.len(), 1);
    assert!(pa[0]["value"].as_f64().is_some_and(|v| v > 0.0 && v.is_finite()), "{pa:?}");

    // In-memory fields remain intact because save_fields=true.
    let (res, _) = e.result("dfs").unwrap();
    assert!(
        !res.solutions.is_empty() && res.solutions.iter().any(|s| !s.fields.is_empty() || !s.cell_fields.is_empty()),
        "RAM SolveResult must keep full fields when save_fields=true"
    );

    // Transient .tmp-jobs/ staged HDF5 must be deleted, NOT left behind.
    let tmp_jobs = ws.join(".tmp-jobs");
    if tmp_jobs.is_dir() {
        let leftovers: Vec<_> = std::fs::read_dir(&tmp_jobs).unwrap().collect();
        assert!(leftovers.is_empty(), "transient staged_h5 leaked in .tmp-jobs: {leftovers:?}");
    }

    // Stored blobs/<rid>.h5 must have @fields_saved = 0, no /mesh, and preview mesh: None.
    let rid = reply["run"]["id"].as_str().unwrap();
    let h5_path = ws.join("workflows/staged-scalars/blobs").join(format!("{rid}.h5"));
    assert!(h5_path.is_file());
    let f = hdf5_pure::File::open_streaming(&h5_path).unwrap();
    assert!(f.group("mesh").is_err(), "scalars-only HDF5 must not contain /mesh");
    let preview = e.read_results_preview(&h5_path).unwrap();
    assert!(preview.mesh.is_none(), "preview on @fields_saved=0 must have mesh: None");
    assert!(preview
        .results
        .iter()
        .all(|(_, r)| r.solutions.iter().all(|s| s.fields.is_empty() && s.cell_fields.is_empty())));

    let _ = std::fs::remove_dir_all(&ws);
}

#[cfg(feature = "hdf5")]
#[test]
fn ws2_persistence_masks_filter_disk_without_mutating_ram() {
    let ws = tmp_dir("ws2-masks");
    let mut e = Engine::new();
    call(&mut e, "project_open", json!({ "path": example("15_soi_wire") }));
    call(
        &mut e,
        "add_absorbing_layer",
        json!({ "name": "pml", "coord": "cartesian", "thickness": 2.0e-7, "layers": 2 }),
    );
    call(&mut e, "add_pml_conditions", json!({ "physics": "ems", "auto_scale": true }));
    call(&mut e, "set_mesh", json!({ "h": 1.2e-7 }));

    call(&mut e, "store_save", json!({ "workspace": ws.to_str().unwrap(), "workflow": "masked" }));
    let ans = call(
        &mut e,
        "solve_run",
        json!({
            "store_fields": "fields",
            "store_field_names": ["E"],
            "store_field_domains": ["Si"],
            "exclude_pml_fields": true
        }),
    );
    let rid = ans["run"]["id"].as_str().unwrap();

    // RAM still retains H field and non-zero cladding/PML E field components.
    let (ram_res, _) = e.result("ems").unwrap();
    let ram_sol = &ram_res.solutions[0];
    assert!(ram_sol.fields.iter().any(|f| f.name == "|H|" || f.name == "Re Hx"), "RAM must keep H fields");

    // Persisted blobs/<rid>.h5 retains ONLY E-family fields (`store_field_names: ["E"]`), and zeroes outside `core`.
    let h5_path = ws.join("workflows/masked/blobs").join(format!("{rid}.h5"));
    let disk = nyx_engine::h5io::read_results(&h5_path).unwrap();
    let (_, disk_res) = &disk.results[0];
    let disk_sol = &disk_res.solutions[0];
    assert!(
        disk_sol.fields.iter().all(|f| matches!(
            f.name.as_str(),
            "E" | "|E|" | "|Exz|" | "|Ey|" | "Ex" | "Ey" | "Ez" | "Re Ex" | "Re Ey" | "Re Ez"
        )) && !disk_sol.fields.is_empty(),
        "only E fields should be persisted, got {:?}",
        disk_sol.fields.iter().map(|f| &f.name).collect::<Vec<_>>()
    );
    let ram_e = ram_sol.fields.iter().find(|f| f.name == "|E|").unwrap();
    let disk_e = disk_sol.fields.iter().find(|f| f.name == "|E|").unwrap();
    let ram_nz = ram_e.values.iter().filter(|v| v.abs() > 1e-12).count();
    let disk_nz = disk_e.values.iter().filter(|v| v.abs() > 1e-12).count();
    assert!(
        disk_nz > 0 && disk_nz < ram_nz,
        "domain/PML mask must keep core DOFs while zeroing excluded ones: {disk_nz} vs {ram_nz}"
    );

    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn ws2_sweep_default_none_estimator_log_headless_modes_and_explicit_xdmf() {
    let ws = tmp_dir("ws2-sweep-default");
    let logs: Arc<Mutex<Vec<String>>> = Arc::new(Mutex::new(Vec::new()));
    let logs_cb = logs.clone();

    let mut e = Engine::new();
    e.set_progress_sink(Some(Arc::new(move |line: &str| {
        logs_cb.lock().unwrap().push(line.to_string());
    })));
    call(&mut e, "project_open", json!({ "path": example("01_capacitor") }));
    call(&mut e, "store_save", json!({ "workspace": ws.to_str().unwrap(), "workflow": "sweep-default" }));

    let sw = call(
        &mut e,
        "sweep_run",
        json!({
            "points": [
                { "label": "p0", "edits": [{ "cmd": "set_mesh", "args": { "h": 0.05 } }] },
                { "label": "p1", "edits": [{ "cmd": "set_mesh", "args": { "h": 0.06 } }] }
            ]
        }),
    )
    .to_string();
    assert!(sw.contains("sweep"), "{sw}");
    let sw_id = serde_json::from_str::<Value>(&sw).unwrap()["sweep"].as_u64().unwrap();
    call(&mut e, "sweep_table", json!({ "sweep": sw_id, "wait_s": 30.0 }));

    {
        let captured = logs.lock().unwrap();
        assert!(
            captured
                .iter()
                .any(|l| l.contains("estimated sweep disk output: 0 MB (none); pass store_fields='none' for 0 MB HDF5")),
            "missing expected disk estimator log: {captured:?}"
        );
    }
    assert_eq!(count_files_with_ext(&ws, "h5"), 0, "default sweep_run must write zero .h5 blobs");

    // Explicit export_results skips XDMF by default and emits XDMF when write_xdmf=true.
    call(&mut e, "solve_run", json!({ "store_fields": "none" }));
    #[cfg(feature = "hdf5")]
    {
        let h5_a = ws.join("exp_default.h5");
        call(&mut e, "export_results", json!({ "path": h5_a.to_str().unwrap() }));
        assert!(h5_a.is_file());
        assert!(!h5_a.with_extension("xdmf").exists(), "default export_results must skip .xdmf");

        let h5_b = ws.join("exp_xdmf.h5");
        call(&mut e, "export_results", json!({ "path": h5_b.to_str().unwrap(), "write_xdmf": true }));
        assert!(h5_b.is_file());
        assert!(h5_b.with_extension("xdmf").is_file(), "write_xdmf=true must emit .xdmf");
    }

    // Headless CLI defaults `modes` solve to "none".
    let mut cli_e = Engine::new();
    cli_e.set_headless_cli(true);
    call(&mut cli_e, "project_open", json!({ "path": example("15_soi_wire") }));
    call(&mut cli_e, "store_save", json!({ "workspace": ws.to_str().unwrap(), "workflow": "cli-modes" }));
    call(&mut cli_e, "solve_run", json!({}));
    assert!(
        !ws.join("workflows/cli-modes/blobs").exists(),
        "headless CLI modes solve must default store_fields to 'none'"
    );

    let _ = std::fs::remove_dir_all(&ws);
}

#[cfg(feature = "hdf5")]
#[test]
fn ws3_retention_keep_last_and_best_k_and_quota_downgrade_and_error() {
    let ws = tmp_dir("ws3-retention");
    let mut e = Engine::new();
    call(&mut e, "project_open", json!({ "path": example("15_soi_wire") }));
    call(&mut e, "store_save", json!({ "workspace": ws.to_str().unwrap(), "workflow": "retain" }));

    // Set keep_fields_last=1 + keep_fields_best_k on neff_re (wider core = highest neff_re!)
    call(
        &mut e,
        "set_output",
        json!({
            "store_fields": "fields",
            "keep_fields_last": 1,
            "keep_fields_best_k": { "metric": "neff_re", "k": 1 }
        }),
    );

    let mut rids = Vec::new();
    // Run 1: w=6.5e-7 (largest neff_re -> best KPI!), Run 2: w=3.5e-7 (lowest -> evicted), Run 3: w=5.0e-7 (latest!)
    for w in [6.5e-7, 3.5e-7, 5.0e-7] {
        call(&mut e, "set_param", json!({ "name": "w", "value": w }));
        let ans = call(&mut e, "solve_run", json!({}));
        rids.push(ans["run"]["id"].as_str().unwrap().to_string());
    }

    let wf = WorkflowDir::open_with(&ws.join("workflows/retain"), nyx_engine::store_link::card_of).unwrap();
    let (runs, bad) = wf.runs_all();
    assert_eq!(bad, 0);
    assert_eq!(runs.len(), 3);
    assert!(wf.blob_h5(&rids[0]).is_file(), "best KPI run must stay protected");
    assert!(!wf.blob_h5(&rids[1]).exists(), "non-top-K older run must have .h5 stripped");
    assert!(wf.blob_h5(&rids[2]).is_file(), "newest keep_fields_last=1 run must be kept");
    assert!(runs[1].artifacts.iter().all(|a| !a.path.ends_with(".h5")), "RunPatch must clear evicted .h5 artifact");
    assert!(runs[1].metrics.contains_key("neff_re"), "metrics in runs.jsonl must remain intact");

    // Quota Downgrade test: set tiny max_workspace_gb so workspace already exceeds it.
    call(
        &mut e,
        "set_output",
        json!({
            "max_workspace_gb": 1e-9,
            "quota_policy": "downgrade",
            "keep_fields_last": null,
            "keep_fields_best_k": null
        }),
    );
    let q_down = call(&mut e, "solve_run", json!({ "store_fields": "fields" }));
    let warns = q_down["warnings"].as_array().cloned().unwrap_or_default();
    assert!(
        warns.iter().any(|w| w.as_str().is_some_and(|s| s.contains("quota_exceeded"))),
        "expected quota_exceeded warning on downgrade: {q_down}"
    );
    let down_rid = q_down["run"]["id"].as_str().unwrap();
    assert!(!wf.blob_h5(down_rid).exists(), "downgraded run must skip fields .h5");

    // Quota Error test: quota_policy="error" fails immediately with quota_exceeded.
    call(&mut e, "set_output", json!({ "quota_policy": "error" }));
    let err = e.call("solve_run", &json!({ "store_fields": "fields" })).unwrap_err().to_string();
    assert!(err.contains("quota_exceeded"), "expected quota_exceeded error, got {err}");

    let _ = std::fs::remove_dir_all(&ws);
}
