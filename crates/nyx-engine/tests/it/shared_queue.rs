// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The queue in the workspace folder (productivity plan Q3, ADR 95). Real processes where the gate is about processes: the queue worker is a
//! program of its own (`nyx-worker --worker FOLDER`), a submitter that exits is a child process (`nyx-worker queue submit`), and a worker is
//! killed with the system's own kill. Two `Engine`s in this test process stand for two front-ends (the window and the MCP server): they share
//! nothing but the folder, which is all two programs would share.

use nyx_engine::shared_queue::{lease_dead, SharedQueue, LEASE_DEAD};
use nyx_engine::Engine;
use nyx_physics::{Error, SolveResult};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

fn worker() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_nyx-worker"))
}

fn example(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples").join(format!("{name}.nyx.json"))
}

/// A folder of its own for each test, and a queue worker that ends soon after the work is done.
fn workspace(tag: &str) -> PathBuf {
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| std::env::set_var("NYX_QUEUE_IDLE_SECS", "3"));
    static N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let d = std::env::temp_dir().join(format!(
        "nyx-sq-{tag}-{}-{}",
        std::process::id(),
        N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)
    ));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn engine(ws: &Path, owner: &str, name: &str) -> Engine {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example(name).to_string_lossy() }))
        .unwrap_or_else(|err| panic!("{name}: {err}"));
    e.set_worker(worker(), false);
    e.set_shared_queue(ws, false);
    e.set_owner(owner);
    e
}

/// 14_box_cavity at a mesh that takes seconds to factorise, saved as a file the command line can submit.
fn slow_project(ws: &Path) -> PathBuf {
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": example("14_box_cavity").to_string_lossy() })).unwrap();
    e.call("set_mesh", &json!({ "h": 0.0028 })).unwrap();
    let p = ws.join("slow.nyx.json");
    e.call("project_save", &json!({ "path": p.to_string_lossy() })).unwrap();
    p
}

fn wait_for(what: &str, secs: u64, mut f: impl FnMut() -> bool) {
    let t = Instant::now();
    while !f() {
        assert!(t.elapsed() < Duration::from_secs(secs), "timed out after {secs} s waiting for: {what}");
        std::thread::sleep(Duration::from_millis(50));
    }
}

fn kill(pid: u32) {
    #[cfg(windows)]
    let _ = Command::new("taskkill").args(["/F", "/PID", &pid.to_string()]).output();
    #[cfg(not(windows))]
    let _ = Command::new("kill").args(["-9", &pid.to_string()]).output();
}

fn state_of(q: &SharedQueue, id: &str) -> String {
    q.item(id).map(|i| i.state_name().to_string()).unwrap_or_else(|| "gone".into())
}

/// Submits `project` from a program that exits at once (the window closed, the script ended) and returns the item's id.
fn submit_from_a_process(ws: &Path, project: &Path, extra: &[&str]) -> String {
    let out = Command::new(worker())
        .args(["queue", "submit", &ws.to_string_lossy(), &project.to_string_lossy()])
        .args(extra)
        .output()
        .expect("the program");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8_lossy(&out.stdout).trim().strip_prefix("queued ").expect("queued <id>").to_string()
}

fn same_numbers(a: &SolveResult, b: &SolveResult, what: &str) {
    assert_eq!(a.physics, b.physics, "{what}");
    assert_eq!(a.dofs, b.dofs, "{what}: unknowns");
    assert_eq!(a.scalars, b.scalars, "{what}: scalars");
    assert_eq!(a.solutions, b.solutions, "{what}: solutions");
}

#[test]
fn two_front_ends_see_one_ordered_queue_and_the_numbers_are_those_of_an_in_process_solve() {
    let ws = workspace("two");
    let q = SharedQueue::new(&ws);
    // the queue worker is started by the first job that needs it; paused, it ranks the items and starts none
    let mut window = engine(&ws, "gui", "01_capacitor");
    let mut agent = engine(&ws, "ai", "02_cantilever");
    q.pause();
    let a = agent.call("queue_submit", &json!({ "shared": true, "priority": 3 })).unwrap()["id"].as_u64().unwrap();
    let w = window.call("queue_submit", &json!({ "shared": true })).unwrap()["id"].as_u64().unwrap();
    // both appear in the folder, ranked: the person's request (priority 1) before the agent's (3), whoever submitted first
    wait_for("both items ranked", 60, || q.items().len() == 2 && q.items().iter().all(|i| i.position.is_some()));
    let items = q.items();
    let first = items.iter().find(|i| i.position == Some(1)).unwrap();
    assert_eq!(first.request.owner, "gui", "{items:?}");
    assert!(q.runner_alive(), "the queue worker runs");
    // each front-end lists the other's item, marked as foreign, and its own
    let seen_by_window = window.call("queue_list", &json!({})).unwrap();
    let seen_by_window = seen_by_window.as_array().unwrap();
    assert!(seen_by_window.iter().any(|e| e["foreign"] == json!(true) && e["owner"] == "ai"), "{seen_by_window:?}");
    assert!(
        seen_by_window.iter().any(|e| e["id"].as_u64() == Some(w) && e["shared_id"].is_string()),
        "{seen_by_window:?}"
    );
    // while the queue is paused nothing started
    assert!(items.iter().all(|i| i.state.is_none()), "{items:?}");
    q.resume();
    let rw = window.call("queue_wait", &json!({ "id": w, "timeout_s": 120.0 })).unwrap();
    let ra = agent.call("queue_wait", &json!({ "id": a, "timeout_s": 120.0 })).unwrap();
    assert!(rw["worker"].is_object() && ra["worker"].is_object(), "{rw} {ra}");
    // the same solves in this process, to the bit
    for (name, e) in [("01_capacitor", &window), ("02_cantilever", &agent)] {
        let mut here = Engine::new();
        here.call("project_open", &json!({ "path": example(name).to_string_lossy() })).unwrap();
        here.call("solve_run", &json!({ "isolate": false })).unwrap();
        for spec in here.project().physics.clone() {
            let (x, _) = here.result(&spec.physics).unwrap();
            let (y, stale) =
                e.result(&spec.physics).unwrap_or_else(|| panic!("{name}: no result for {}", spec.physics));
            assert!(!stale);
            same_numbers(x, y, name);
        }
    }
    // the front-ends collected their items: nothing is left but the history, which the queue worker wrote (one row per run, not two)
    assert!(q.items().is_empty(), "{:?}", q.items());
    let rows = std::fs::read_to_string(ws.join("solve_history.jsonl")).unwrap_or_default();
    assert_eq!(rows.lines().count(), 2, "one history row for each run: {rows}");
}

#[test]
fn closing_the_front_end_leaves_the_queued_item_running_and_its_results_are_kept() {
    let ws = workspace("close");
    let q = SharedQueue::new(&ws);
    // a program submits and exits: nothing of it is alive
    let id = submit_from_a_process(&ws, &example("01_capacitor"), &[]);
    wait_for("the item to be done", 90, || state_of(&q, &id) == "done");
    let item = q.item(&id).unwrap();
    assert!(item.state.as_ref().unwrap().has_results);
    assert!(q.item_dir(&id).join("results.h5").exists(), "the results file is there for whoever comes back");
    // a new front-end finds it, lists it as another program's, and opens its results
    let mut e = Engine::new();
    e.set_shared_queue(&ws, false);
    let list = e.call("queue_list", &json!({ "state": "done" })).unwrap();
    assert!(
        list.as_array().unwrap().iter().any(|v| v["shared_id"] == json!(id) && v["foreign"] == json!(true)),
        "{list}"
    );
    let path = item.to_json(&q)["results"].as_str().unwrap().to_string();
    e.set_worker(worker(), false);
    e.call("open_results", &json!({ "path": path })).unwrap();
    assert!(e.result("dfs").is_some(), "the results of the item are open");
    // the command line lists it too
    let out = Command::new(worker()).args(["queue", "list", &ws.to_string_lossy()]).output().unwrap();
    assert!(String::from_utf8_lossy(&out.stdout).contains(&id), "{}", String::from_utf8_lossy(&out.stdout));
}

#[test]
fn killing_a_solver_fails_only_its_item() {
    let ws = workspace("killsolver");
    let q = SharedQueue::new(&ws);
    let slow = slow_project(&ws);
    let a = submit_from_a_process(&ws, &slow, &[]);
    let b = submit_from_a_process(&ws, &example("01_capacitor"), &[]);
    wait_for("the slow item to run in a solver child", 90, || {
        q.item(&a).and_then(|i| i.state).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
    });
    kill(q.item(&a).unwrap().state.unwrap().child_pid.unwrap());
    wait_for("the killed item to fail and the next to be done", 120, || {
        state_of(&q, &a) == "failed" && state_of(&q, &b) == "done"
    });
    let err = q.item(&a).unwrap().state.unwrap().error.unwrap().to_string();
    assert!(err.contains("stopped without an answer") && err.contains("Nothing else was affected"), "{err}");
    assert!(q.runner_alive() || state_of(&q, &b) == "done", "the queue worker went on");
}

#[test]
fn a_queue_worker_that_was_killed_fails_the_item_it_ran_and_the_next_one_runs_the_rest() {
    let ws = workspace("killrunner");
    let q = SharedQueue::new(&ws);
    let slow = slow_project(&ws);
    let a = submit_from_a_process(&ws, &slow, &[]);
    wait_for("the slow item to run", 90, || {
        q.item(&a).and_then(|i| i.state).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
    });
    let lease: Value = serde_json::from_str(&std::fs::read_to_string(q.root().join("runner.lock")).unwrap()).unwrap();
    kill(lease["pid"].as_u64().unwrap() as u32);
    let b = submit_from_a_process(&ws, &example("01_capacitor"), &[]);
    // the dead lease goes stale; whoever looks next starts a queue worker (as a waiting job does every two seconds)
    wait_for("the new queue worker to fail the old item and run the new one", 120, || {
        let _ = q.ensure_runner(&worker());
        state_of(&q, &a) == "failed" && state_of(&q, &b) == "done"
    });
    let err = q.item(&a).unwrap().state.unwrap().error.unwrap().to_string();
    assert!(err.contains("queue worker"), "{err}");
}

#[test]
fn a_cancel_from_another_program_stops_a_running_solve_at_once_and_a_queued_one_never_runs() {
    let ws = workspace("cancel");
    let q = SharedQueue::new(&ws);
    let slow = slow_project(&ws);
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": slow.to_string_lossy() })).unwrap();
    e.set_worker(worker(), false);
    e.set_shared_queue(&ws, false);
    let running = e.call("queue_submit", &json!({ "shared": true })).unwrap()["id"].as_u64().unwrap();
    wait_for("it to run in a solver child", 90, || {
        q.items().first().and_then(|i| i.state.clone()).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
    });
    // a second item behind it, from a process that exits
    let queued = submit_from_a_process(&ws, &example("01_capacitor"), &[]);
    // another program cancels both by their ids
    let mut other = Engine::new();
    other.set_shared_queue(&ws, false);
    let ids: Vec<String> = q.items().iter().map(|i| i.request.id.clone()).collect();
    let t = Instant::now();
    for id in ids.iter().rev() {
        assert_eq!(other.call("queue_cancel", &json!({ "shared_id": id })).unwrap()["cancelled"], json!(true));
    }
    let err = e.call("queue_wait", &json!({ "id": running, "timeout_s": 60.0 })).unwrap_err();
    assert!(matches!(err, Error::Cancelled), "{err}");
    assert!(t.elapsed() < Duration::from_secs(5), "a kill does not wait for a factorisation: {:?}", t.elapsed());
    wait_for("the queued item to be cancelled", 30, || state_of(&q, &queued) == "cancelled");
}

#[test]
fn hold_release_and_priority_work_on_items_by_their_shared_id() {
    let ws = workspace("steer");
    let q = SharedQueue::new(&ws);
    let held = submit_from_a_process(&ws, &example("01_capacitor"), &["--hold"]);
    let other = submit_from_a_process(&ws, &example("01_capacitor"), &["--priority", "3"]);
    wait_for("the unheld item to be done", 90, || state_of(&q, &other) == "done");
    assert_eq!(state_of(&q, &held), "held", "a held item does not start");
    let mut e = Engine::new();
    e.set_shared_queue(&ws, false);
    assert_eq!(
        e.call("queue_set_priority", &json!({ "shared_id": held, "priority": 1 })).unwrap()["changed"],
        json!(true)
    );
    assert_eq!(e.call("queue_release", &json!({ "shared_id": held })).unwrap()["released"], json!(true));
    wait_for("the released item to be done", 90, || state_of(&q, &held) == "done");
    assert_eq!(q.item(&held).unwrap().priority, 1);
    let got = e.call("queue_get", &json!({ "shared_id": held })).unwrap();
    assert_eq!(got["state"], json!("done"), "{got}");
}

#[test]
fn a_job_waiting_in_the_workspace_queue_does_not_block_this_engines_own_heavy_lane() {
    let ws = workspace("lanes");
    let q = SharedQueue::new(&ws);
    let mut e = engine(&ws, "gui", "01_capacitor");
    q.pause();
    let id = e.call("queue_submit", &json!({ "shared": true })).unwrap()["id"].as_u64().unwrap();
    wait_for("the item to be written", 60, || !q.items().is_empty());
    // the shared job is queued remotely; an in-process solve of the same engine runs at once
    let t = Instant::now();
    e.call("solve_run", &json!({ "isolate": false, "shared": false })).unwrap();
    assert!(t.elapsed() < Duration::from_secs(30));
    wait_for("the job to say it is queued in the workspace queue", 30, || {
        let entry = e.call("queue_get", &json!({ "id": id })).unwrap();
        entry["stage"].as_str().unwrap_or("").contains("queued")
            && entry["state"] == json!("running")
            && entry["lane"] == json!("shared")
    });
    q.resume();
    e.call("queue_wait", &json!({ "id": id, "timeout_s": 120.0 })).unwrap();
}

#[test]
fn a_wait_with_no_timeout_for_a_job_in_a_paused_or_held_queue_is_refused_and_does_not_hang() {
    let ws = workspace("blocked");
    let q = SharedQueue::new(&ws);
    let mut e = engine(&ws, "ai", "01_capacitor");
    q.pause();
    let id = e.call("queue_submit", &json!({ "shared": true })).unwrap()["id"].as_u64().unwrap();
    wait_for("the item to be written", 60, || !q.items().is_empty());
    assert!(e.job_blocked(id).is_some_and(|w| w.contains("paused")), "{:?}", e.job_blocked(id));
    let err = e.call("job_wait", &json!({ "id": id })).unwrap_err().to_string();
    assert!(err.contains("cannot start") && err.contains("paused"), "{err}");
    q.resume();
    let sid = q.items()[0].request.id.clone();
    assert!(q.hold(&sid));
    wait_for("the item to be held and unstarted", 10, || e.job_blocked(id).is_some_and(|w| w.contains("held")));
    assert!(q.release(&sid));
    e.call("queue_wait", &json!({ "id": id, "timeout_s": 120.0 })).unwrap();
}

#[test]
fn configured_lease_dead_overrides_default_and_recovers_killed_worker_promptly() {
    match std::env::var("NYX_SQ_LEASE_CHILD").ok().as_deref() {
        Some("validate") => {
            assert_eq!(LEASE_DEAD, Duration::from_secs(15));
            assert_eq!(lease_dead(), LEASE_DEAD);
            for bad in ["", "   ", "0", "-2.5", "NaN", "inf", "-inf", "abc"] {
                std::env::set_var("NYX_QUEUE_LEASE_DEAD_SECS", bad);
                assert_eq!(lease_dead(), LEASE_DEAD, "invalid value {bad:?} must fall back to default");
            }
            std::env::set_var("NYX_QUEUE_LEASE_DEAD_SECS", "0.5");
            assert_eq!(lease_dead(), Duration::from_secs(1));
            std::env::set_var("NYX_QUEUE_LEASE_DEAD_SECS", " 45 ");
            assert_eq!(lease_dead(), Duration::from_secs(45));
            std::env::set_var("NYX_QUEUE_LEASE_DEAD_SECS", "0.001");
            assert_eq!(lease_dead(), Duration::from_secs(1));
            std::env::set_var("NYX_QUEUE_LEASE_DEAD_SECS", "9999999");
            assert_eq!(lease_dead(), Duration::from_secs(86_400));
            return;
        }
        Some("takeover") => {
            assert_eq!(lease_dead(), Duration::from_secs(1));
            let ws = workspace("lease-dead");
            let q = SharedQueue::new(&ws);
            let slow = slow_project(&ws);
            let a = submit_from_a_process(&ws, &slow, &[]);
            wait_for("slow item running in solver child", 90, || {
                q.item(&a).and_then(|i| i.state).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
            });
            let lease: Value =
                serde_json::from_str(&std::fs::read_to_string(q.root().join("runner.lock")).unwrap()).unwrap();
            kill(lease["pid"].as_u64().unwrap() as u32);
            // With NYX_QUEUE_LEASE_DEAD_SECS=1, the dead lease must expire well before the 6s default.
            let t_dead = Instant::now();
            wait_for("custom 1s lease expires promptly", 4, || !q.runner_alive());
            assert!(
                t_dead.elapsed() < Duration::from_secs(4),
                "expected < 4s lease expiry with NYX_QUEUE_LEASE_DEAD_SECS=1, took {:?}",
                t_dead.elapsed()
            );
            let b = submit_from_a_process(&ws, &example("01_capacitor"), &[]);
            wait_for("replacement worker fails killed item and runs next item", 90, || {
                let _ = q.ensure_runner(&worker());
                state_of(&q, &a) == "failed" && state_of(&q, &b) == "done"
            });
            let _ = std::fs::remove_dir_all(&ws);
            return;
        }
        _ => {}
    }

    let exe = std::env::current_exe().unwrap();
    let out_val = Command::new(&exe)
        .args([
            "--exact",
            "shared_queue::configured_lease_dead_overrides_default_and_recovers_killed_worker_promptly",
            "--nocapture",
        ])
        .env_remove("NYX_QUEUE_LEASE_DEAD_SECS")
        .env("NYX_SQ_LEASE_CHILD", "validate")
        .output()
        .expect("spawn lease validation child");
    assert!(
        out_val.status.success(),
        "lease validation child failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out_val.stdout),
        String::from_utf8_lossy(&out_val.stderr)
    );

    let out_take = Command::new(&exe)
        .args([
            "--exact",
            "shared_queue::configured_lease_dead_overrides_default_and_recovers_killed_worker_promptly",
            "--nocapture",
        ])
        .env("NYX_QUEUE_LEASE_DEAD_SECS", "1")
        .env("NYX_QUEUE_IDLE_SECS", "3")
        .env("NYX_SQ_LEASE_CHILD", "takeover")
        .output()
        .expect("spawn lease takeover child");
    assert!(
        out_take.status.success(),
        "lease takeover child failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out_take.stdout),
        String::from_utf8_lossy(&out_take.stderr)
    );
}

#[test]
fn shared_id_traversal_and_symlink_items_are_refused_and_idle_secs_is_clamped() {
    use nyx_engine::shared_queue::{validate_id, RunnerOptions};

    if std::env::var("NYX_SQ_IDLE_CHILD").ok().as_deref() == Some("probe") {
        let ws = workspace("idle-clamp");
        for (raw, expected) in [
            ("0", Duration::ZERO),
            ("12.5", Duration::from_secs_f64(12.5)),
            ("9999999", Duration::from_secs(86_400)),
            ("-5.0", Duration::from_secs(30)),
            ("NaN", Duration::from_secs(30)),
            ("inf", Duration::from_secs(30)),
            ("-inf", Duration::from_secs(30)),
            ("not_a_number", Duration::from_secs(30)),
        ] {
            std::env::set_var("NYX_QUEUE_IDLE_SECS", raw);
            let opts = RunnerOptions::standard(&ws);
            assert_eq!(opts.idle_exit, expected, "NYX_QUEUE_IDLE_SECS={raw:?}");
        }
        let _ = std::fs::remove_dir_all(&ws);
        return;
    }

    assert!(validate_id("1795967520000-001a2b-001").is_ok());
    assert!(validate_id("job_01").is_ok());
    let too_long = "a".repeat(65);
    for bad in ["", "../x", "..", "a/b", "a\\b", "a.b", "con", "CON", "nul", "lpt9", "id:stream", &too_long] {
        assert!(validate_id(bad).is_err(), "validate_id must reject {bad:?}");
    }

    let ws = workspace("traversal");
    let q = SharedQueue::new(&ws);
    let mut e = Engine::new();
    e.set_shared_queue(&ws, false);

    // Plant an item-looking file outside `queue/items` so `../x` would resolve to it if unguarded
    let escaped = q.root().join("x");
    std::fs::create_dir_all(&escaped).unwrap();
    std::fs::write(
        escaped.join("request.json"),
        json!({
            "id": "../x", "owner": "ai", "priority": 2, "label": "escape", "targets": ["dfs"],
            "stamp": "s", "submitted_ms": 0, "force": false, "estimate": null, "from_pid": 1
        })
        .to_string(),
    )
    .unwrap();

    for bad_id in ["../x", "..", "a/b", "con", ""] {
        for (cmd, args) in [
            ("queue_get", json!({ "shared_id": bad_id })),
            ("queue_cancel", json!({ "shared_id": bad_id })),
            ("queue_hold", json!({ "shared_id": bad_id })),
            ("queue_release", json!({ "shared_id": bad_id })),
            ("queue_set_priority", json!({ "shared_id": bad_id, "priority": 1 })),
        ] {
            let err = e.call(cmd, &args).unwrap_err();
            assert!(matches!(err, Error::Invalid(_)), "{cmd} {args} -> {err:?}");
        }
    }
    assert!(!escaped.join("cancel").exists(), "traversal must not touch outside queue/items");

    // Symlink/junction item folder inside queue/items must be ignored/refused
    std::fs::create_dir_all(q.root().join("items")).unwrap();
    let link_item = q.item_dir("symlinked_item");
    #[cfg(unix)]
    std::os::unix::fs::symlink(&escaped, &link_item).unwrap();
    #[cfg(windows)]
    {
        let status = Command::new("cmd").args(["/C", "mklink", "/J"]).arg(&link_item).arg(&escaped).output().unwrap();
        assert!(status.status.success());
    }
    assert!(q.item("symlinked_item").is_none());
    assert!(!q.cancel("symlinked_item"));
    assert!(!q.remove("symlinked_item"));
    assert!(!escaped.join("cancel").exists() && escaped.exists());

    // Subprocess check for NYX_QUEUE_IDLE_SECS clamping
    let exe = std::env::current_exe().unwrap();
    let out = Command::new(&exe)
        .args([
            "--exact",
            "shared_queue::shared_id_traversal_and_symlink_items_are_refused_and_idle_secs_is_clamped",
            "--nocapture",
        ])
        .env("NYX_SQ_IDLE_CHILD", "probe")
        .output()
        .expect("spawn idle secs probe");
    assert!(
        out.status.success(),
        "idle secs probe failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );

    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn lease_loss_cancels_running_solver_child_and_suppresses_state_and_order_writes() {
    let ws = workspace("lease-loss-e2e");
    let q = SharedQueue::new(&ws);
    let slow = slow_project(&ws);
    let id = submit_from_a_process(&ws, &slow, &[]);
    wait_for("slow item running in solver child", 90, || {
        q.item(&id).and_then(|i| i.state).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
            && q.runner_status().is_some_and(|st| st.active_slots == 1 && st.queue_depth == 0)
    });

    // Steal runner.lock with a foreign token BEFORE planting the order.json sentinel so the active
    // coordinator cannot overwrite order.json in the window between the two writes.
    let order_path = q.root().join("order.json");
    let foreign = json!({
        "version": 1,
        "pid": std::process::id(),
        "token": "new-owner-token",
        "started_ms": 1,
        "host_id": "new-owner-host",
        "boot_id": "b",
        "uid": 0,
        "pid_ns_inode": 0,
        "epoch": 1,
        "seq": 1
    });
    std::fs::write(q.root().join("runner.lock"), foreign.to_string()).unwrap();
    std::fs::write(&order_path, b"[\"sentinel-owner\"]").unwrap();

    // Give the stale queue worker time to detect lease loss, kill its child, and exit without overwriting state.json or order.json
    let orig_lease: Value =
        serde_json::from_str(&std::fs::read_to_string(q.root().join("runner.lock")).unwrap()).unwrap();
    assert_eq!(orig_lease["token"], "new-owner-token");

    std::thread::sleep(Duration::from_millis(800));
    let item_after = q.item(&id).expect("item present");
    let st = item_after.state.expect("state present");
    assert_eq!(st.state, "running", "stale worker must suppress final state.json write on lease loss: {st:?}");
    assert!(st.ended_ms.is_none());
    assert_eq!(
        std::fs::read_to_string(&order_path).unwrap(),
        "[\"sentinel-owner\"]",
        "stale worker must not overwrite order.json after lease loss"
    );

    let _ = std::fs::remove_dir_all(&ws);
}

#[allow(clippy::too_many_arguments)]
fn write_raw_item(
    q: &SharedQueue,
    owner: &str,
    priority: u8,
    project: &Path,
    est_bytes: Option<u64>,
    chain_key: Option<&str>,
    mesh_dim: Option<u8>,
    mesh_cells: Option<u64>,
    timeout_s: Option<f64>,
) -> String {
    static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let items_dir = q.root().join("items");
    std::fs::create_dir_all(&items_dir).unwrap();
    let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
    let id = format!(
        "{:013}-{:06x}-{:03x}",
        std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_millis() + n as u128,
        std::process::id() & 0xff_ffff,
        n & 0xfff
    );
    let item_dir = q.item_dir(&id);
    std::fs::create_dir_all(&item_dir).unwrap();
    std::fs::copy(project, item_dir.join("project.nyx.json")).unwrap();
    let proj_json = std::fs::read_to_string(project).unwrap();
    let p: Value = serde_json::from_str(&proj_json).unwrap();
    let targets: Vec<String> =
        p["physics"].as_array().unwrap().iter().filter_map(|ph| ph["physics"].as_str().map(String::from)).collect();
    std::fs::write(
        item_dir.join("job.json"),
        json!({ "targets": targets, "materials": {}, "warm": false, "save_fields": false }).to_string(),
    )
    .unwrap();
    let est = est_bytes.map(|b| nyx_engine::estimate::Estimate {
        bytes: b,
        bytes_with_margin: b,
        seconds: Some(2.0),
        runs: 2,
        extrapolated: false,
        exponent: 1.5,
    });
    let req = nyx_engine::shared_queue::Request {
        id: id.clone(),
        owner: owner.into(),
        session: None,
        priority,
        label: format!("test-{n}"),
        targets,
        stamp: format!("stamp-{n}"),
        submitted_ms: 1_700_000_000_000 + n,
        force: false,
        chain_key: chain_key.map(String::from),
        mesh_dim,
        mesh_cells,
        estimate: est,
        from_pid: std::process::id(),
        save_fields: false,
        post_analyses: vec![],
        memory_wait_timeout_s: timeout_s,
    };
    std::fs::write(item_dir.join("request.json"), json!(req).to_string()).unwrap();
    id
}

#[test]
fn multi_slot_concurrent_execution_and_scout_first_same_band_unlock() {
    use nyx_engine::shared_queue::{run_queue, RunnerOptions};
    use std::sync::Arc;

    let ws = workspace("multi-scout");
    let q = SharedQueue::new(&ws);
    let slow = slow_project(&ws);

    let gib = 1024 * 1024 * 1024u64;
    let probe: nyx_engine::estimate::MemoryProbe = Arc::new(move || Some((64 * gib, 50 * gib)));
    let mut opts = RunnerOptions::standard(&ws);
    opts.worker = worker();
    opts.idle_exit = Duration::from_millis(600);
    opts.tick = Duration::from_millis(50);
    opts.probe = probe;
    opts.max_concurrent_solves = Some(2);

    // 1) Estimated slow pair runs concurrently in 2 slots with runner_status telemetry
    let a = write_raw_item(&q, "cli", 2, &slow, Some(500_000_000), None, None, None, None);
    let b = write_raw_item(&q, "cli", 2, &slow, Some(500_000_000), None, None, None, None);
    let ws_c = ws.clone();
    let runner = std::thread::spawn(move || run_queue(&ws_c, &opts).unwrap());

    wait_for("both estimated slow jobs run concurrently", 60, || {
        q.runner_status().is_some_and(|st| st.active_slots == 2 && st.slots.len() == 2)
    });
    wait_for("both multi-slot jobs complete", 90, || state_of(&q, &a) == "done" && state_of(&q, &b) == "done");
    runner.join().unwrap();

    // 2) Scout-First: unestimated item runs solo even when 2 slots exist, then unlocks same-band parallelism for points 2 & 3
    let ws2 = workspace("scout-unlock");
    let q2 = SharedQueue::new(&ws2);
    let slow2 = slow_project(&ws2);
    let mut e = Engine::new();
    e.call("project_open", &json!({ "path": slow2.to_string_lossy() })).unwrap();
    e.call("set_mesh", &json!({ "h": 0.003 })).unwrap();
    let p2 = ws2.join("med.nyx.json");
    e.call("project_save", &json!({ "path": p2.to_string_lossy() })).unwrap();
    e.call("mesh_build", &json!({})).unwrap();
    let cells = e.model().unwrap().mesh().n_cells() as u64;
    let chain = "ems";

    // Pause first so all 3 submit with no prior history rows
    let s1 = write_raw_item(&q2, "cli", 2, &p2, None, Some(chain), Some(3), Some(cells), None);
    let s2 = write_raw_item(&q2, "cli", 2, &slow2, None, Some(chain), Some(3), Some(cells), None);
    let s3 = write_raw_item(&q2, "cli", 2, &slow2, None, Some(chain), Some(3), Some(cells), None);

    let probe2: nyx_engine::estimate::MemoryProbe = Arc::new(move || Some((64 * gib, 50 * gib)));
    let mut opts2 = RunnerOptions::standard(&ws2);
    opts2.worker = worker();
    opts2.idle_exit = Duration::from_millis(800);
    opts2.tick = Duration::from_millis(40);
    opts2.probe = probe2;
    opts2.max_concurrent_solves = Some(2);

    let ws2_c = ws2.clone();
    let runner2 = std::thread::spawn(move || run_queue(&ws2_c, &opts2).unwrap());
    let mut scout_status = None;
    wait_for("scout #1 starts solo", 30, || {
        if let Some(st) = q2.runner_status() {
            if st.slots.iter().any(|sl| sl.id == s1) {
                scout_status = Some(st);
                return true;
            }
        }
        false
    });
    let st = scout_status.expect("runner_status containing scout #1");
    assert_eq!(st.active_slots, 1, "Scout-First must keep slots at 1 while unestimated scout runs (got {st:?})");
    wait_for("after scout finishes, s2 and s3 unlock multi-slot concurrency", 90, || {
        state_of(&q2, &s1) == "done" && q2.runner_status().is_some_and(|st| st.active_slots == 2)
    });
    wait_for("all scout + same-band items complete", 90, || {
        state_of(&q2, &s2) == "done" && state_of(&q2, &s3) == "done"
    });
    runner2.join().unwrap();

    let _ = std::fs::remove_dir_all(&ws);
    let _ = std::fs::remove_dir_all(&ws2);
}

#[test]
fn ram_backfill_and_borrowable_p1_fast_lane_and_multi_slot_lease_loss() {
    use nyx_engine::shared_queue::{run_queue, RunnerOptions};
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::sync::Arc;

    let gib = 1024 * 1024 * 1024u64;

    // 1) RAM backfill past blocked head + timeout failure on un-runnable head
    let ws = workspace("backfill");
    let q = SharedQueue::new(&ws);
    let head_big = write_raw_item(&q, "cli", 2, &example("01_capacitor"), Some(20 * gib), None, None, None, Some(0.5));
    let small_1 = write_raw_item(&q, "cli", 2, &example("01_capacitor"), Some(gib), None, None, None, None);
    let small_2 = write_raw_item(&q, "cli", 2, &example("01_capacitor"), Some(gib), None, None, None, None);
    let small_3 = write_raw_item(&q, "cli", 2, &example("01_capacitor"), Some(gib), None, None, None, None);
    let small_4 = write_raw_item(&q, "cli", 2, &example("01_capacitor"), Some(gib), None, None, None, None);

    let free = Arc::new(AtomicU64::new(10 * gib));
    let free_c = Arc::clone(&free);
    let mut opts = RunnerOptions::standard(&ws);
    opts.worker = worker();
    opts.idle_exit = Duration::from_millis(600);
    opts.tick = Duration::from_millis(40);
    opts.probe = Arc::new(move || Some((32 * gib, free_c.load(Ordering::Relaxed))));
    opts.max_concurrent_solves = Some(4);

    let ws_c = ws.clone();
    let runner = std::thread::spawn(move || run_queue(&ws_c, &opts).unwrap());
    wait_for("backfilled small items complete while head_big waits/times out", 90, || {
        state_of(&q, &small_1) == "done"
            && state_of(&q, &small_2) == "done"
            && state_of(&q, &small_3) == "done"
            && state_of(&q, &small_4) == "done"
            && state_of(&q, &head_big) == "failed"
    });
    let err = q.item(&head_big).unwrap().state.unwrap().error.unwrap().to_string();
    assert!(err.contains("timed out") && err.contains("waiting for memory"), "{err}");
    runner.join().unwrap();

    // 2) Borrowable P1 fast-lane preempts full P2 slots and finishes immediately
    let ws_fl = workspace("fastlane");
    let q_fl = SharedQueue::new(&ws_fl);
    let slow = slow_project(&ws_fl);
    let bg = write_raw_item(&q_fl, "ai", 2, &slow, Some(gib), None, None, None, None);
    let mut opts_fl = RunnerOptions::standard(&ws_fl);
    opts_fl.worker = worker();
    opts_fl.idle_exit = Duration::from_millis(600);
    opts_fl.tick = Duration::from_millis(40);
    opts_fl.probe = Arc::new(move || Some((32 * gib, 28 * gib)));
    opts_fl.max_concurrent_solves = Some(1);

    let ws_fl_c = ws_fl.clone();
    let runner_fl = std::thread::spawn(move || run_queue(&ws_fl_c, &opts_fl).unwrap());
    wait_for("background P2 slot occupied", 60, || {
        q_fl.item(&bg).and_then(|i| i.state).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
    });
    let p1 = write_raw_item(&q_fl, "gui", 1, &example("01_capacitor"), Some(500_000_000), None, None, None, None);
    wait_for("P1 finishes via borrowable fast-lane while P2 runs or finishes", 60, || state_of(&q_fl, &p1) == "done");
    wait_for("background P2 completes cleanly after P1", 90, || state_of(&q_fl, &bg) == "done");
    runner_fl.join().unwrap();

    // 3) Multi-slot lease loss kills all active slot children and suppresses post-loss writes
    let ws_ll = workspace("multi-lease-loss");
    let q_ll = SharedQueue::new(&ws_ll);
    let slow_ll = slow_project(&ws_ll);
    let s_a = write_raw_item(&q_ll, "cli", 2, &slow_ll, Some(500_000_000), None, None, None, None);
    let s_b = write_raw_item(&q_ll, "cli", 2, &slow_ll, Some(500_000_000), None, None, None, None);
    let mut opts_ll = RunnerOptions::standard(&ws_ll);
    opts_ll.worker = worker();
    opts_ll.idle_exit = Duration::from_secs(5);
    opts_ll.tick = Duration::from_millis(50);
    opts_ll.probe = Arc::new(move || Some((32 * gib, 28 * gib)));
    opts_ll.max_concurrent_solves = Some(2);

    let ws_ll_c = ws_ll.clone();
    let runner_ll = std::thread::spawn(move || run_queue(&ws_ll_c, &opts_ll).unwrap());
    wait_for("both slow slots have live child PIDs", 60, || {
        q_ll.item(&s_a).and_then(|i| i.state).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
            && q_ll.item(&s_b).and_then(|i| i.state).is_some_and(|s| s.state == "running" && s.child_pid.is_some())
            && q_ll.runner_status().is_some_and(|st| st.active_slots == 2 && st.queue_depth == 0)
    });
    let order_path = q_ll.root().join("order.json");
    let foreign = json!({
        "version": 1,
        "pid": std::process::id(),
        "token": "multi-thief-token",
        "started_ms": 1,
        "host_id": "other-host",
        "boot_id": "b",
        "uid": 0,
        "pid_ns_inode": 0,
        "epoch": 1,
        "seq": 1
    });
    std::fs::write(q_ll.root().join("runner.lock"), foreign.to_string()).unwrap();
    std::fs::write(&order_path, b"[\"sentinel-multi\"]").unwrap();
    runner_ll.join().unwrap();
    assert_eq!(std::fs::read_to_string(&order_path).unwrap(), "[\"sentinel-multi\"]");
    for id in [&s_a, &s_b] {
        let st = q_ll.item(id).unwrap().state.unwrap();
        assert_eq!(st.state, "running", "post-loss write suppressed for {id}: {st:?}");
        assert!(st.ended_ms.is_none());
    }

    let _ = std::fs::remove_dir_all(&ws);
    let _ = std::fs::remove_dir_all(&ws_fl);
    let _ = std::fs::remove_dir_all(&ws_ll);
}
