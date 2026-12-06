// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! A worker that dies (here on purpose, by `NYX_WORKER_DRILL=abort`, which makes `nyx-worker` abort a moment after it starts, as the allocator does
//! when memory runs out) fails its job and nothing else: the engine, its results and the next job are intact (productivity plan P4, ADR 86).
//! The test sets an environment variable, so it is the only test of this binary.

use nyx_engine::{Engine, JobState};
use serde_json::json;
use std::path::PathBuf;

fn example(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(format!("{name}.nyx.json"))
        .to_string_lossy()
        .into_owned()
}

#[test]
fn a_worker_that_crashes_fails_its_job_and_the_next_job_runs() {
    if std::env::var_os("NYX_WORKER_CRASH_SUBPROC").as_deref() != Some("1".as_ref()) {
        let exe = std::env::current_exe().unwrap();
        let status = std::process::Command::new(exe)
            .args(["--exact", "worker_crash::a_worker_that_crashes_fails_its_job_and_the_next_job_runs", "--nocapture"])
            .env("NYX_WORKER_CRASH_SUBPROC", "1")
            .status()
            .unwrap();
        assert!(status.success(), "worker_crash subprocess failed with {status}");
        return;
    }

    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("02_cantilever") })).unwrap();
    // a result the crash must not touch
    e.call("solve_run", &json!({})).unwrap();
    let before = e.result("sms").unwrap().0.clone();
    e.set_worker(PathBuf::from(env!("CARGO_BIN_EXE_nyx-worker")), false);
    std::env::set_var("NYX_WORKER_DRILL", "abort");
    let a = e.call("solve_run", &json!({ "isolate": true, "wait": false })).unwrap()["job"].as_u64().unwrap();
    // queued behind it, in this process
    let b = e.call("queue_submit", &json!({ "isolate": false })).unwrap()["id"].as_u64().unwrap();
    let err = e.wait(a).unwrap_err().to_string();
    assert!(err.contains("worker process stopped without an answer"), "{err}");
    assert!(err.contains("Nothing else was affected"), "{err}");
    assert!(matches!(e.jobs().info(a).unwrap().state, JobState::Failed(_)));
    // the next job starts by itself and finishes; the earlier result is still there
    let ok = e.wait(b).unwrap();
    assert_eq!(ok["state"], "done");
    assert!(
        std::sync::Arc::ptr_eq(&before, e.result("sms").unwrap().0) || e.result("sms").unwrap().0.dofs == before.dofs
    );
    std::env::remove_var("NYX_WORKER_DRILL");
}

#[test]
fn worker_crash_in_optimize_and_sensitivity_fails_only_that_job_and_respawns() {
    if std::env::var_os("NYX_WORKER_CRASH_SUBPROC").as_deref() != Some("1".as_ref()) {
        let exe = std::env::current_exe().unwrap();
        let status = std::process::Command::new(exe)
            .args([
                "--exact",
                "worker_crash::worker_crash_in_optimize_and_sensitivity_fails_only_that_job_and_respawns",
                "--nocapture",
            ])
            .env("NYX_WORKER_CRASH_SUBPROC", "1")
            .status()
            .unwrap();
        assert!(status.success(), "worker_crash optimize/sensitivity subprocess failed with {status}");
        return;
    }

    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("15_soi_wire") })).unwrap();
    e.set_worker(PathBuf::from(env!("CARGO_BIN_EXE_nyx-worker")), false);

    // Warm up persistent worker first so crash exercises an already-warm child process.
    let warm = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert_eq!(warm["worker"]["reused"], json!(false), "{warm}");
    let pid0 = warm["worker"]["pid"].as_u64().expect("warm worker pid");
    let before = e.result("ems").unwrap().0.clone();

    std::env::set_var("NYX_WORKER_DRILL", "abort");

    let opt_id = e
        .call(
            "optimize_run",
            &json!({
                "physics": "ems",
                "objective": { "kind": "effective_index", "mode": 0, "target_neff": 2.45 },
                "params": [{ "kind": "param_var", "name": "w", "min": 3e-7, "max": 7e-7 }],
                "max_iters": 2,
                "isolate": true,
                "wait": false
            }),
        )
        .unwrap()["job"]
        .as_u64()
        .unwrap();
    let opt_err = e.wait(opt_id).unwrap_err().to_string();
    assert!(opt_err.contains("worker process stopped without an answer"), "{opt_err}");
    assert!(matches!(e.jobs().info(opt_id).unwrap().state, JobState::Failed(_)));
    assert_eq!(e.result("ems").unwrap().0.scalars, before.scalars);

    let sens_id = e
        .call(
            "sensitivity_run",
            &json!({
                "physics": "ems",
                "objective": { "kind": "effective_index", "mode": 0 },
                "params": [{ "kind": "param_var", "name": "w" }],
                "isolate": true,
                "wait": false
            }),
        )
        .unwrap()["job"]
        .as_u64()
        .unwrap();
    let sens_err = e.wait(sens_id).unwrap_err().to_string();
    assert!(sens_err.contains("worker process stopped without an answer"), "{sens_err}");
    assert!(matches!(e.jobs().info(sens_id).unwrap().state, JobState::Failed(_)));

    std::env::remove_var("NYX_WORKER_DRILL");

    let respawned = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert_eq!(respawned["worker"]["reused"], json!(false), "{respawned}");
    let pid1 = respawned["worker"]["pid"].as_u64().expect("respawned worker pid");
    assert_ne!(pid1, pid0);

    let reused = e.call("solve_run", &json!({ "isolate": true })).unwrap();
    assert_eq!(reused["worker"]["reused"], json!(true), "{reused}");
    assert_eq!(reused["worker"]["pid"].as_u64(), Some(pid1), "{reused}");
}
