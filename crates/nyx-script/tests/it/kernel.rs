// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The kernel (productivity plan S7, ADR [94]): one session that outlives a script, a command that waits for a job that cannot block for ever,
//! `params`, the futures of `nyx.aio`, the refusal of the commands that discard the project, and a worker that dies replaced from the last dump.

use std::path::PathBuf;
use std::time::Duration;

use nyx_engine::Engine;
use nyx_script::kernel::{destructive_commands, Kernel, Step};
use nyx_script::{Limits, Options};
use serde_json::{json, Value};

fn root(name: &str) -> PathBuf {
    static N: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let d = std::env::temp_dir().join(format!(
        "nyx-kernel-test-{name}-{}-{}",
        std::process::id(),
        N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn kernel(e: &Engine, limits: Limits) -> Kernel {
    let opts = Options {
        root: root("k"),
        worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
        on_print: None,
    };
    Kernel::new(e, limits, opts).unwrap()
}

/// Runs to the end (no time limit) and returns the value.
fn go(k: &mut Kernel, e: &mut Engine, src: &str) -> Result<Value, nyx_script::RunError> {
    match k.run(e, "t.nys", src, None, None, true)? {
        Step::Done(o) => Ok(o.value),
        Step::Running(p) => panic!("still running, waiting for {}", p.waiting),
    }
}

/// A 2D silicon wire that solves in a few seconds, not yet solved.
const MODEL: &str = r#"
nyx.project_new(dim=2, title="kernel")
nyx.set_param(name="w", value=5e-7)
nyx.add_rect(name="box", min=[-2.0e-6, -2.0e-6], max=[2.0e-6, 0.0])
nyx.add_rect(name="clad", min=[-2.0e-6, 0.0], max=[2.0e-6, 2.0e-6])
nyx.add_rect(name="core", min=["-w/2", 0.0], max=["w/2", 2.2e-7])
nyx.add_overlay(regions=[{"name": "BOX", "input": "box"}, {"name": "Clad", "input": "clad"}, {"name": "Si", "input": "core"}])
nyx.add_physics(physics="ems", study="modes", study_params={"freq": 299792458.0 / 1.55e-6, "n_target": 2.9, "n_modes": 2})
for reg, mat in [("BOX", "silica"), ("Clad", "silica"), ("Si", "silicon")]:
    nyx.set_material(physics="ems", region=reg, material=mat)
nyx.set_mesh(h=5e-7, adapt_scale=0.4)
"#;

#[test]
fn variables_and_functions_live_from_one_script_to_the_next_and_check_leaves_nothing() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    go(&mut k, &mut e, "x = 41\ndef f(a):\n    return a + x\n").unwrap();
    assert_eq!(go(&mut k, &mut e, "f(1)").unwrap(), json!(42));
    // the static check knows the variables of the session, and still refuses what is not there
    k.check(&mut e, "c.nys", "f(x) + 1").unwrap();
    let err = k.check(&mut e, "c.nys", "zz + 1").unwrap_err();
    assert!(err.contains("zz"), "{err}");
    let err = k
        .check(&mut e, "c.nys", "nyx.set_param(nam='w', value=1)")
        .unwrap_err();
    assert!(err.contains("nam") || err.contains("name"), "{err}");
    // a checked script is not run: its assignment is not in the session
    k.check(&mut e, "c.nys", "q = 5").unwrap();
    assert!(
        go(&mut k, &mut e, "q").unwrap_err().contains("q"),
        "q must not exist"
    );
    // and a failed script does not end the session
    assert_eq!(go(&mut k, &mut e, "x").unwrap(), json!(41));
}

#[test]
fn params_reach_the_script_and_a_default_stands_in_for_a_missing_one() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    let src = "params.get('w', 7.0) * 2";
    let Step::Done(o) = k
        .run(&mut e, "t.nys", src, Some(&json!({ "w": 3.0 })), None, true)
        .unwrap()
    else {
        panic!()
    };
    assert_eq!(o.value, json!(6.0));
    let Step::Done(o) = k.run(&mut e, "t.nys", src, None, None, true).unwrap() else {
        panic!()
    };
    assert_eq!(o.value, json!(14.0));
    // a script that reads params type-checks
    k.check(&mut e, "c.nys", "params['w'] + 1").unwrap();
    // pre-command runtime faults must not be swallowed
    let err_zero = k.check(&mut e, "c.nys", "1 / 0").unwrap_err();
    assert!(err_zero.contains("ZeroDivisionError"), "{err_zero}");
    let err_val = k.check(&mut e, "c.nys", "int('abc')").unwrap_err();
    assert!(err_val.contains("ValueError"), "{err_val}");
}

#[test]
fn a_command_that_waits_for_a_job_yields_then_continues_and_gives_the_value_of_the_blocking_call() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    go(&mut k, &mut e, MODEL).unwrap();
    let src = "print('before')\nr = nyx.solve_run(physics='ems')\nprint('after')\nr";
    // 1 ms: the solve takes longer, so the script stays paused at the call
    let first = k
        .run(
            &mut e,
            "t.nys",
            src,
            None,
            Some(Duration::from_millis(1)),
            true,
        )
        .unwrap();
    let Step::Running(p) = first else {
        panic!("a solve cannot finish in 1 ms")
    };
    assert_eq!(p.printed, vec!["before".to_string()]);
    assert!(p.waiting.contains("solve_run"), "{}", p.waiting);
    assert!(k.waiting().is_some());
    // another script cannot start while this one waits
    let err = k.run(&mut e, "t2.nys", "1", None, None, true).unwrap_err();
    assert!(
        err.contains("still running") && err.contains("script_wait"),
        "{err}"
    );
    let done = k.wait(&mut e, Some(Duration::from_secs(120))).unwrap();
    let Step::Done(o) = done else {
        panic!("the solve takes less than two minutes")
    };
    assert_eq!(o.printed, vec!["after".to_string()]);
    assert!(
        o.value.get("job").is_some() || o.value.get("results").is_some() || o.value.is_object(),
        "{}",
        o.value
    );
    // the commands the host sent to poll are not the script's: one solve_run is one call
    assert_eq!(o.calls, 1);
    assert!(k.waiting().is_none());
    // the engine has the result, as after a blocking solve
    let info = e.call("result_info", &Value::Null).unwrap();
    assert!(info.to_string().contains("ems"), "{info}");
}

#[test]
fn cancel_abandons_a_waiting_script_and_the_variables_of_the_finished_ones_stay() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    go(&mut k, &mut e, MODEL).unwrap();
    go(&mut k, &mut e, "kept = 123").unwrap();
    let first = k
        .run(
            &mut e,
            "t.nys",
            "lost = 1\nnyx.solve_run(physics='ems')",
            None,
            Some(Duration::from_millis(1)),
            true,
        )
        .unwrap();
    assert!(matches!(first, Step::Running(_)));
    k.cancel(&mut e).unwrap();
    assert!(k.waiting().is_none());
    assert!(k.cancel(&mut e).is_err(), "nothing is left to cancel");
    assert_eq!(go(&mut k, &mut e, "kept").unwrap(), json!(123));
    assert!(
        go(&mut k, &mut e, "lost").is_err(),
        "the abandoned script's variables are gone"
    );
}

#[test]
fn a_job_that_cannot_start_is_an_error_not_an_endless_wait() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    go(&mut k, &mut e, MODEL).unwrap();
    go(&mut k, &mut e, "nyx.queue_pause()").unwrap();
    let t = std::time::Instant::now();
    let err = k
        .run(
            &mut e,
            "t.nys",
            "nyx.solve_run(physics='ems')",
            None,
            None,
            true,
        )
        .unwrap_err();
    assert!(
        err.contains("cannot start") && err.contains("paused"),
        "{err}"
    );
    assert!(t.elapsed().as_secs() < 20, "took {:?}", t.elapsed());
    // a wait with its own timeout on such a job returns its entry, as the engine's does
    go(&mut k, &mut e, "nyx.queue_resume()").unwrap();
}

#[test]
fn commands_that_discard_the_project_need_the_flag() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    assert!(nyx_script::kernel::is_destructive("open_results"));
    for src in [
        "nyx.project_new(dim=2, title='x')",
        "nyx.call('project_new', dim=2, title='x')",
        "nyx.open_results(path='res.h5')",
        "nyx.call('open_results', path='res.h5')",
        "cmd = 'project_' + 'new'\nnyx.call(cmd, dim=2, title='x')",
        "fn_alias = nyx.project_new\nfn_alias(dim=2, title='x')",
        "cmd = 'open_' + 'results'\nnyx.call(cmd, path='res.h5')",
        "fn_alias = nyx.open_results\nfn_alias(path='res.h5')",
    ] {
        assert!(
            !src.starts_with("cmd =") && !src.starts_with("fn_alias =")
                || destructive_commands(src).is_empty(),
            "dynamic alias should bypass AST scan so runtime gate is exercised: {src}"
        );
        let err = k.run(&mut e, "t.nys", src, None, None, false).unwrap_err();
        assert!(err.contains("allow_destructive"), "{src}: {err}");
    }
    // host::run_with_destructive(..., false) also blocks dynamic destructive calls
    let opts = Options {
        root: root("host_destr"),
        worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
        on_print: None,
    };
    for dyn_src in [
        "cmd = 'project_' + 'new'\nnyx.call(cmd, dim=2)",
        "fn_alias = nyx.project_new\nfn_alias(dim=2)",
    ] {
        assert!(destructive_commands(dyn_src).is_empty());
        let err = nyx_script::host::run_with_destructive(
            &mut e,
            "dyn.nys",
            dyn_src,
            &Limits::default(),
            &opts,
            false,
        )
        .unwrap_err();
        assert!(err.contains("allow_destructive"), "{dyn_src}: {err}");
    }
    // a script can still catch the refusal and the session goes on
    let Step::Done(o) = k.run(&mut e, "t.nys", "try:\n    nyx.project_new(dim=2)\n    r = 'ran'\nexcept RuntimeError:\n    r = 'refused'\nr", None, None, false).unwrap() else { panic!() };
    assert_eq!(o.value, json!("refused"));
    assert!(matches!(
        k.run(
            &mut e,
            "t.nys",
            "nyx.project_new(dim=2, title='x')",
            None,
            None,
            true
        )
        .unwrap(),
        Step::Done(_)
    ));
    // a command that does not discard anything needs nothing
    assert!(matches!(
        k.run(&mut e, "t.nys", "nyx.project_info()", None, None, false)
            .unwrap(),
        Step::Done(_)
    ));
}

#[test]
fn futures_gather_the_waits_and_the_value_is_the_value_of_the_blocking_call() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    go(&mut k, &mut e, MODEL).unwrap();
    let r = go(&mut k, &mut e, "import asyncio\nrs = await asyncio.gather(nyx.aio.solve_run(physics='ems'), nyx.aio.solve_run(physics='ems'))\nlen(rs)").unwrap();
    assert_eq!(r, json!(2));
    // a single awaited future gives what the blocking call gives
    let a = go(
        &mut k,
        &mut e,
        "r = await nyx.aio.solve_run(physics='ems')\nsorted(r.keys())",
    )
    .unwrap();
    let b = go(
        &mut k,
        &mut e,
        "sorted(nyx.solve_run(physics='ems').keys())",
    )
    .unwrap();
    assert_eq!(a, b);
    // a failure raises at the await and the script can catch it
    let r = go(&mut k, &mut e, "try:\n    await nyx.aio.job_wait(id=987654)\n    r = 'no error'\nexcept RuntimeError as ex:\n    r = 'caught'\nr").unwrap();
    assert_eq!(r, json!("caught"));
    // an await in a script that is not a coroutine of its own also type-checks
    k.check(
        &mut e,
        "c.nys",
        "import asyncio\nawait asyncio.gather(nyx.aio.solve_run(physics='ems'))",
    )
    .unwrap();
}

#[test]
fn a_future_left_pending_has_its_job_cancelled() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    go(&mut k, &mut e, MODEL).unwrap();
    // started and never awaited: the script ends, the job must not be left running for nobody
    go(&mut k, &mut e, "f = nyx.aio.solve_run(physics='ems')\n1").unwrap();
    let t = std::time::Instant::now();
    loop {
        let jobs = e.call("job_list", &Value::Null).unwrap().to_string();
        if !jobs.contains("\"running\"") && !jobs.contains("\"queued\"") {
            break;
        }
        assert!(t.elapsed().as_secs() < 60, "the job is still going: {jobs}");
        std::thread::sleep(Duration::from_millis(100));
    }
}

#[test]
fn a_worker_that_dies_is_replaced_and_the_variables_of_the_finished_scripts_are_back() {
    let mut e = Engine::new();
    let mut k = kernel(
        &e,
        Limits {
            memory_bytes: 64 << 20,
            seconds: 20.0,
            ..Limits::default()
        },
    );
    go(&mut k, &mut e, "kept = 5").unwrap();
    let err = go(
        &mut k,
        &mut e,
        "big = [0]\nwhile True:\n    big = big + big\n",
    )
    .unwrap_err();
    assert!(err.to_lowercase().contains("memory"), "{err}");
    assert_eq!(go(&mut k, &mut e, "kept + 1").unwrap(), json!(6));
    // the engine is the same one throughout
    e.call("project_new", &json!({ "dim": 2, "title": "alive" }))
        .unwrap();
}

#[test]
fn a_script_error_names_the_line_and_the_session_goes_on() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    let err = go(
        &mut k,
        &mut e,
        "a = 1\nnyx.set_param(name='w', value=None)\n",
    )
    .unwrap_err();
    assert!(err.contains("line 2") && err.contains("set_param"), "{err}");
    assert_eq!(go(&mut k, &mut e, "a = 2\na + 1").unwrap(), json!(3));
}

#[test]
fn timeout_validation_rejects_bad_floats_and_clamps_large_durations() {
    let e = Engine::new();
    for bad in [-1.0, f64::NAN, f64::INFINITY, 1e308] {
        let opts = Options {
            root: root("bad_limit"),
            worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
            on_print: None,
        };
        let err = match Kernel::new(
            &e,
            Limits {
                seconds: bad,
                ..Limits::default()
            },
            opts,
        ) {
            Ok(_) => panic!("expected Limits::seconds={bad} to fail"),
            Err(err) => err,
        };
        assert!(err.contains("limits.seconds"), "{err}");
    }

    let mut e = Engine::new();
    let mut k = kernel(
        &e,
        Limits {
            seconds: 1e10,
            ..Limits::default()
        },
    );
    assert_eq!(go(&mut k, &mut e, "1 + 1").unwrap(), json!(2));

    for bad_py in ["-1.0", "float('nan')", "float('inf')", "1e308"] {
        let src = format!("nyx.job_wait(id=1, timeout_s={bad_py})");
        let err = go(&mut k, &mut e, &src).unwrap_err();
        assert!(err.contains("timeout_s"), "{src}: {err}");
    }
    let err = go(&mut k, &mut e, "nyx.job_wait(id=999999, timeout_s=1e10)").unwrap_err();
    assert!(err.contains("999999") && !err.contains("overflow"), "{err}");
}

#[test]
fn printer_caps_multibyte_utf8_output_on_char_boundary() {
    let mut e = Engine::new();
    let mut k = kernel(
        &e,
        Limits {
            output_bytes: 5,
            ..Limits::default()
        },
    );
    let Step::Done(o) = k
        .run(
            &mut e,
            "utf8.nys",
            "print('ééé')\nprint('abc')\n42",
            None,
            None,
            true,
        )
        .unwrap()
    else {
        panic!("expected Step::Done");
    };
    assert_eq!(o.value, json!(42));
    let total: usize = o.printed.iter().map(String::len).sum();
    assert!(total <= 5, "printed bytes exceeded cap: {:?}", o.printed);

    let mut k2 = kernel(
        &e,
        Limits {
            output_bytes: 2,
            ..Limits::default()
        },
    );
    let Step::Done(o2) = k2
        .run(&mut e, "emoji.nys", "print('🎉')\n7", None, None, true)
        .unwrap()
    else {
        panic!("expected Step::Done");
    };
    assert_eq!(o2.value, json!(7));
    let total2: usize = o2.printed.iter().map(String::len).sum();
    assert!(total2 <= 2, "printed bytes exceeded cap: {:?}", o2.printed);
}

#[test]
fn network_commands_are_refused_in_script_mode() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());

    for src in [
        "nyx.fetch_material(source='mp', target='mp-149', name='si_test')",
        "nyx.call('fetch_material', source='aflow', target='Si')",
        "nyx.search_remote_materials(query='silicon', live=True)",
    ] {
        let err = go(&mut k, &mut e, src).unwrap_err();
        assert!(
            err.contains("refused") || err.contains("script"),
            "{src}: {err}"
        );
    }

    // Catching in Python keeps the session usable, and offline search (live=False) still works.
    let res = go(
        &mut k,
        &mut e,
        "try:\n    nyx.fetch_material(source='mp', target='mp-149', name='si_test')\n    caught = False\nexcept RuntimeError:\n    caught = True\noffline = nyx.search_remote_materials(query='silicon', live=False)\n[caught, bool(offline)]",
    )
    .unwrap();
    assert_eq!(res, json!([true, true]));
}

#[test]
fn destructive_commands_detects_direct_and_dynamic_calls_and_ignores_comments_and_strings() {
    let src = r#"
# nyx.project_new(dim=2)
msg = "nyx.project_open(path='a.nyx.json')"
nyx.project_info()
nyx.call("project_info")
nyx.project_new(dim=2, title="first")
nyx.call("project_load", path="b.nyx.json")
def helper():
    nyx.remove_feature(name="core")
    nyx.project_new(dim=3)
nyx.call("remove_material", name="Si")
nyx.open_results(path="c.h5")
"#;
    assert_eq!(
        destructive_commands(src),
        vec![
            "project_new",
            "project_load",
            "remove_feature",
            "remove_material",
            "open_results"
        ]
    );
    assert!(destructive_commands("def broken(:").is_empty());
}

#[test]
fn mesh_export_open_and_sweep_table_yield_running_and_dry_run_convergence_returns_plan() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    go(&mut k, &mut e, MODEL).unwrap();

    // convergence_check(dry_run=True) returns the plan immediately without starting a job
    let Step::Done(dry) = k
        .run(
            &mut e,
            "dry.nys",
            "nyx.convergence_check(physics='ems', dry_run=True)",
            None,
            Some(Duration::ZERO),
            true,
        )
        .unwrap()
    else {
        panic!("dry_run convergence_check must return immediately");
    };
    assert_eq!(dry.calls, 1);
    assert!(dry.value.is_object(), "{}", dry.value);
    assert!(k.waiting().is_none());

    // Make the mesh finer so mesh_build, export_results, open_results, and sweep_table outlast a short deadline
    go(&mut k, &mut e, "nyx.set_mesh(h=4e-8, adapt_scale=0.4)").unwrap();

    // mesh_build yields Step::Running then completes on wait
    let first = k
        .run(
            &mut e,
            "mesh.nys",
            "nyx.mesh_build()",
            None,
            Some(Duration::ZERO),
            true,
        )
        .unwrap();
    let Step::Running(p) = first else {
        panic!("expected mesh_build to yield Step::Running on 0ms wait");
    };
    assert!(p.waiting.contains("mesh_build"), "{}", p.waiting);
    assert!(k.waiting_job().is_some());
    let Step::Done(done) = k.wait(&mut e, Some(Duration::from_secs(60))).unwrap() else {
        panic!("expected mesh_build to finish");
    };
    assert_eq!(done.calls, 1);
    assert!(done.value.is_object(), "{}", done.value);

    // Solve once so export_results and open_results have a result to write and reload
    go(&mut k, &mut e, "nyx.solve_run(physics='ems')").unwrap();

    let first = k
        .run(
            &mut e,
            "exp.nys",
            "nyx.export_results(path='res.h5')",
            None,
            Some(Duration::ZERO),
            true,
        )
        .unwrap();
    let Step::Running(p) = first else {
        panic!("expected export_results to yield Step::Running on 0ms wait");
    };
    assert!(p.waiting.contains("export_results"), "{}", p.waiting);
    assert!(k.waiting_job().is_some());
    let Step::Done(done) = k.wait(&mut e, Some(Duration::from_secs(60))).unwrap() else {
        panic!("expected export_results to finish");
    };
    assert_eq!(done.calls, 1);
    assert!(done.value.get("path").is_some(), "{}", done.value);

    let first = k
        .run(
            &mut e,
            "open.nys",
            "nyx.open_results(path='res.h5')",
            None,
            Some(Duration::ZERO),
            true,
        )
        .unwrap();
    let Step::Running(p) = first else {
        panic!("expected open_results to yield Step::Running on 0ms wait");
    };
    assert!(p.waiting.contains("open_results"), "{}", p.waiting);
    assert!(k.waiting_job().is_some());
    let Step::Done(done) = k.wait(&mut e, Some(Duration::from_secs(60))).unwrap() else {
        panic!("expected open_results to finish");
    };
    assert_eq!(done.calls, 1);

    // sweep_table with wait_s > 0 yields Step::Running with waiting_job() == None and finishes on wait
    let sw = go(
        &mut k,
        &mut e,
        "nyx.sweep_run(series={'cmd': 'set_param', 'args': {'name': 'w'}, 'field': 'value', 'values': [4.5e-7, 5.0e-7]})",
    )
    .unwrap();
    let sweep_id = sw["sweep"].as_u64().unwrap();
    let err = go(
        &mut k,
        &mut e,
        &format!("nyx.sweep_table(sweep={sweep_id}, wait_s=-1.0)"),
    )
    .unwrap_err();
    assert!(err.contains("wait_s"), "{err}");

    let first = k
        .run(
            &mut e,
            "sw.nys",
            &format!("nyx.sweep_table(sweep={sweep_id}, wait_s=120.0)"),
            None,
            Some(Duration::from_millis(1)),
            true,
        )
        .unwrap();
    let Step::Running(p) = first else {
        panic!("expected sweep_table to yield Step::Running on 1ms wait");
    };
    assert!(p.waiting.contains("sweep_table"), "{}", p.waiting);
    assert!(
        k.waiting_job().is_none(),
        "sweep_table has no single job id"
    );
    let Step::Done(done) = k.wait(&mut e, Some(Duration::from_secs(120))).unwrap() else {
        panic!("expected sweep_table to complete");
    };
    assert_eq!(done.value["complete"], json!(true), "{}", done.value);
    assert_eq!(done.calls, 1);
}

#[test]
fn unknown_kwarg_suggests_closest_parameter_with_did_you_mean() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());

    for (src, bad, good) in [
        ("nyx.set_param(nam='w', value=1)", "nam", "name"),
        ("nyx.aio.solve_run(physcs='ems')", "physcs", "physics"),
        ("nyx.call('set_param', nam='w', value=1)", "nam", "name"),
    ] {
        let err = k.check(&mut e, "lint.nys", src).unwrap_err();
        assert!(
            err.contains(bad) && err.contains("did you mean") && err.contains(good),
            "{src}: {err}"
        );
        let run_err = k
            .run(&mut e, "lint.nys", src, None, None, true)
            .unwrap_err();
        assert!(
            run_err.contains(bad) && run_err.contains("did you mean") && run_err.contains(good),
            "{src}: {run_err}"
        );
    }

    // **kwargs splat must not be rejected statically
    k.check(
        &mut e,
        "splat.nys",
        "kw = {'name': 'w', 'value': 1}\nnyx.set_param(**kw)",
    )
    .unwrap();
    k.check(
        &mut e,
        "call_splat.nys",
        "kw = {'name': 'w', 'value': 1}\nnyx.call('set_param', **kw)",
    )
    .unwrap();
}

#[test]
fn case_insensitive_axis_z_passes_static_check() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());

    k.check(
        &mut e,
        "axis.nys",
        "nyx.add_cylinder(base=[0, 0, 0], axis='z', r=1.0, h=1.0)",
    )
    .unwrap();
    k.check(&mut e, "axis_pml.nys", "nyx.add_absorbing_layer(axis='z')")
        .unwrap();
    // Non-literal expressions (variables, f-strings, calls) are never rejected
    k.check(
        &mut e,
        "dyn.nys",
        "ax = 'z'\nnyx.add_cylinder(base=[0, 0, 0], axis=ax, r=1.0, h=1.0)",
    )
    .unwrap();
}

#[test]
fn invalid_enum_string_literal_fails_static_check() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());

    for (src, bad, suggestion) in [
        ("nyx.add_physics(physics='emz')", "emz", "ems"),
        ("nyx.set_mesh(pml_mode='aut')", "aut", "auto"),
        (
            "nyx.add_cylinder(base=[0, 0, 0], axis='w', r=1.0, h=1.0)",
            "w",
            "X",
        ),
        (
            "nyx.figure(physics='ems', path='out.png', plane='q')",
            "q",
            "x",
        ),
    ] {
        let err = k.check(&mut e, "enum.nys", src).unwrap_err();
        assert!(
            err.contains(bad) && err.contains("did you mean") && err.contains(suggestion),
            "{src}: {err}"
        );
        let run_err = k
            .run(&mut e, "enum.nys", src, None, None, true)
            .unwrap_err();
        assert!(
            run_err.contains(bad)
                && run_err.contains("did you mean")
                && run_err.contains(suggestion),
            "{src}: {run_err}"
        );
    }
}

#[test]
fn runtime_traceback_hides_prelude_and_rewrites_filename() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());

    let err = go(
        &mut k,
        &mut e,
        "a = 1\nnyx.set_param(name='w', value=None)\n",
    )
    .unwrap_err();
    assert!(
        !err.contains("_nyx_host"),
        "traceback leaked _nyx_host: {err}"
    );
    assert!(
        !err.contains("<python-input-0>"),
        "traceback leaked <python-input-0>: {err}"
    );
    assert!(
        !err.contains("<python-input-"),
        "traceback leaked <python-input-*>: {err}"
    );
    assert!(
        err.contains("t.nys"),
        "traceback should name active script: {err}"
    );
    assert!(
        err.contains("line 2") && err.contains("set_param") && err.contains("RuntimeError"),
        "{err}"
    );

    // Also through a user-defined helper function
    let err2 = go(
        &mut k,
        &mut e,
        "def helper():\n    nyx.set_param(name='w', value=None)\nhelper()\n",
    )
    .unwrap_err();
    assert!(
        !err2.contains("_nyx_host"),
        "traceback leaked _nyx_host: {err2}"
    );
    assert!(
        !err2.contains("<python-input-"),
        "traceback leaked <python-input-*>: {err2}"
    );
    assert!(
        err2.contains("t.nys") && err2.contains("helper") && err2.contains("RuntimeError"),
        "{err2}"
    );
}

#[test]
fn kernel_extra_roots_allows_additional_roots_and_restores_prior_engine_roots() {
    let pre_root = root("pre");
    let main_root = root("main");
    let extra_root = root("extra");
    let outside_root = root("outside");

    let mut e = Engine::new();
    e.set_path_roots(vec![pre_root.clone()]).unwrap();
    let expected_before = e.path_roots().to_vec();

    let mut k = Kernel::new(
        &e,
        Limits::default(),
        Options {
            root: main_root.clone(),
            worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
            on_print: None,
        },
    )
    .unwrap();
    k.set_extra_roots(vec![extra_root.clone()]);

    let extra_file = extra_root
        .join("extra.nyx.json")
        .to_string_lossy()
        .replace('\\', "/");
    let pre_file = pre_root
        .join("pre.nyx.json")
        .to_string_lossy()
        .replace('\\', "/");
    let out_file = outside_root
        .join("out.nyx.json")
        .to_string_lossy()
        .replace('\\', "/");

    go(
        &mut k,
        &mut e,
        &format!(
            "nyx.project_new(dim=2, title='multi')\nnyx.project_save(path='main.nyx.json')\nnyx.project_save(path={extra_file:?})"
        ),
    )
    .unwrap();
    assert!(main_root.join("main.nyx.json").is_file());
    assert!(extra_root.join("extra.nyx.json").is_file());
    assert_eq!(
        e.path_roots(),
        expected_before.as_slice(),
        "prior engine path_roots must be restored after run"
    );

    for bad in [&pre_file, &out_file] {
        let err = go(&mut k, &mut e, &format!("nyx.project_save(path={bad:?})")).unwrap_err();
        assert!(
            err.contains("outside") || err.contains("folder"),
            "{bad}: {err}"
        );
    }
    assert_eq!(
        e.path_roots(),
        expected_before.as_slice(),
        "prior engine path_roots must be restored after error"
    );

    for d in [pre_root, main_root, extra_root, outside_root] {
        let _ = std::fs::remove_dir_all(&d);
    }
}

#[test]
fn run_error_preserves_printed_lines_on_soft_and_fatal_failures_and_run_with_params_forwards_params(
) {
    let mut e = Engine::new();
    let r = root("print-err");
    let opts = Options {
        root: r.clone(),
        worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
        on_print: None,
    };

    // 1. Soft runtime error preserves earlier print() lines and call count
    let err_soft = nyx_script::host::run(
        &mut e,
        "fail.nys",
        "print('alpha')\nnyx.project_info()\nprint('beta')\nraise ValueError('boom')",
        &Limits::default(),
        &opts,
    )
    .unwrap_err();
    assert_eq!(
        err_soft.printed,
        vec!["alpha".to_string(), "beta".to_string()]
    );
    assert_eq!(err_soft.calls, 1);
    assert!(
        err_soft.message.contains("ValueError") && err_soft.message.contains("boom"),
        "{err_soft}"
    );

    // 2. Fatal call-limit failure in Kernel::settle_session also preserves printed lines
    let mut k = Kernel::new(
        &e,
        Limits {
            calls: 1,
            ..Limits::default()
        },
        opts.clone(),
    )
    .unwrap();
    let err_fatal = k
        .run(
            &mut e,
            "fatal.nys",
            "print('before-limit')\nnyx.project_info()\nnyx.project_info()",
            None,
            None,
            true,
        )
        .unwrap_err();
    assert_eq!(err_fatal.printed, vec!["before-limit".to_string()]);
    assert!(err_fatal.message.contains("call limit"), "{err_fatal}");

    // 3. host::run_with_params forwards `Some(params)` to `Kernel::run`
    let out = nyx_script::host::run_with_params(
        &mut e,
        "params.nys",
        "print(f\"k={params['k']}\")\n[params['n'] * 2, params['s']]",
        &json!({ "k": "ok", "n": 21, "s": "hi" }),
        &Limits::default(),
        &opts,
    )
    .unwrap();
    assert_eq!(out.printed, vec!["k=ok".to_string()]);
    assert_eq!(out.value, json!([42, "hi"]));

    let _ = std::fs::remove_dir_all(&r);
}

#[test]
fn figure_wrappers_compact_signature_lint_usage_and_outcome_images() {
    let mut e = Engine::new();
    let r = root("fig-wrappers");
    let opts = Options {
        root: r.clone(),
        worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
        on_print: None,
    };
    let mut k = Kernel::new(&e, Limits::default(), opts).unwrap();

    // 1. compact_signature includes required and optional params on a single line
    let catalog = e.catalog();
    let set_param = catalog.iter().find(|c| c.name == "set_param").unwrap();
    let sp_sig = nyx_script::stubs::compact_signature(set_param);
    assert!(!sp_sig.contains('\n'), "{sp_sig}");
    assert!(
        sp_sig.starts_with("nyx.set_param(*,")
            && sp_sig.contains("name")
            && sp_sig.contains("value"),
        "{sp_sig}"
    );
    let fig_desc = catalog.iter().find(|c| c.name == "figure").unwrap();
    let fig_sig = nyx_script::stubs::compact_signature(fig_desc);
    assert!(!fig_sig.contains('\n'), "{fig_sig}");
    assert!(
        fig_sig.starts_with("nyx.figure(*,")
            && fig_sig.contains("source=...")
            && fig_sig.contains("kind=...")
            && fig_sig.contains("z_scale=..."),
        "{fig_sig}"
    );

    // 2. Unknown kwarg and invalid enum fail fast with both did-you-mean and usage line
    for (src, needle_usage) in [
        (
            "nyx.geometry_figure(bogus=1)",
            "usage: nyx.geometry_figure(",
        ),
        ("nyx.mesh_figure(bogus=1)", "usage: nyx.mesh_figure("),
        ("nyx.figure(kind='bad_kind')", "usage: nyx.figure("),
    ] {
        let chk = k.check(&mut e, "bad_fig.nys", src).unwrap_err();
        assert!(
            chk.contains("did you mean") && chk.contains(needle_usage),
            "{src}: {chk}"
        );
        let run_err = k
            .run(&mut e, "bad_fig.nys", src, None, None, true)
            .unwrap_err();
        assert!(
            run_err.contains("did you mean") && run_err.contains(needle_usage),
            "{src}: {run_err}"
        );
    }

    // 3. geometry_figure and mesh_figure pass static check and attach Outcome.images
    let ok_src = r#"
nyx.project_new(dim=2, title='wrap', h=0.25e-6)
nyx.add_rect(name='box', min=[-1e-6, -1e-6], max=[1e-6, 1e-6])
nyx.add_overlay(regions=[{'name': 'Si', 'input': 'box'}])
nyx.add_physics(physics='ems', study='modes', order=1)
nyx.set_material(physics='ems', region='Si', material='silicon')
[nyx.geometry_figure(), nyx.mesh_figure()]
"#;
    k.check(&mut e, "good_fig.nys", ok_src).unwrap();
    let Step::Done(out) = k
        .run(&mut e, "good_fig.nys", ok_src, None, None, true)
        .unwrap()
    else {
        panic!("expected Step::Done");
    };
    assert_eq!(out.images.len(), 2, "expected 2 inline images");
    assert!(
        e.take_inline_images().is_empty(),
        "engine buffer must be drained"
    );
    assert_eq!(out.value[0]["source"], "geometry");
    assert_eq!(out.value[0]["kind"], "quad");
    assert_eq!(out.value[1]["source"], "mesh");
    assert_eq!(out.value[1]["kind"], "quad");

    // 4. Error after inline image clears side-channel
    let err_src = "nyx.geometry_figure()\nraise ValueError('boom')";
    assert!(k
        .run(&mut e, "err_fig.nys", err_src, None, None, true)
        .is_err());
    assert!(
        e.take_inline_images().is_empty(),
        "failed script must clear inline images"
    );

    let _ = std::fs::remove_dir_all(&r);
}

#[test]
fn atomic_script_rollback_and_with_transaction_semantics() {
    let mut e = Engine::new();
    let mut k = kernel(&e, Limits::default());
    // Seed initial solved model + stashed slot (`saved_results`) + Python variable
    go(&mut k, &mut e, &format!("{MODEL}\nnyx.solve_run(physics='ems')\nnyx.stash_result(physics='ems', name='keep_slot')\nkept_var = 77")).unwrap();

    let stamp_before = e.stamp();
    let gen_before = e.generation();
    assert_eq!(e.saved_result_names(), vec!["keep_slot".to_string()]);

    // 1. atomic=true failure restores Engine stamp, bumps generation, preserves saved_results, AND rolls back Python VM globals!
    let err = k
        .run_with_atomic(
            &mut e,
            "atomic_fail.nys",
            "dirty_var = 999\nnyx.set_param(name='w', value=1.23e-6)\nnyx.geometry_figure()\nraise RuntimeError('boom')",
            None,
            None,
            true,
            true,
        )
        .unwrap_err();
    assert!(err.message.contains("boom"), "{}", err.message);
    assert_eq!(
        e.stamp(),
        stamp_before,
        "atomic rollback must restore bit-identical stamp"
    );
    assert!(
        e.generation() > gen_before,
        "atomic rollback must bump generation"
    );
    assert_eq!(
        e.saved_result_names(),
        vec!["keep_slot".to_string()],
        "saved_results must survive rollback"
    );
    assert!(
        e.take_inline_images().is_empty(),
        "rollback must clear inline images"
    );

    // Verify kept_var survived and dirty_var was rolled back via pre-script worker dump
    assert_eq!(go(&mut k, &mut e, "kept_var").unwrap(), json!(77));
    let dirty_err = go(&mut k, &mut e, "dirty_var").unwrap_err();
    assert!(
        dirty_err.message.contains("dirty_var"),
        "expected dirty_var rolled back, got: {}",
        dirty_err.message
    );

    // 2. Python `with nyx.transaction():` + nested transaction rollback
    let txn_src = r#"
with nyx.transaction():
    nyx.set_param(name='w', value=0.6e-6)
    try:
        with nyx.transaction():
            nyx.set_param(name='w', value=0.9e-6)
            raise ValueError('inner fail')
    except ValueError:
        pass
    # outer transaction stays at 0.6e-6 and commits on exit
[p['value'] for p in nyx.project_info()['params'] if p['name'] == 'w'][0]
"#;
    let txn_out = go(&mut k, &mut e, txn_src).unwrap();
    assert!(
        (txn_out.as_f64().unwrap() - 0.6e-6).abs() < 1e-12,
        "{txn_out}"
    );

    // Outer `with nyx.transaction():` unhandled exception rolls back engine before propagation
    let stamp_mid = e.stamp();
    let gen_mid = e.generation();
    let outer_err = k
        .run(
            &mut e,
            "with_fail.nys",
            "with nyx.transaction():\n    nyx.set_param(name='w', value=0.123e-6)\n    raise RuntimeError('outer fail')",
            None,
            None,
            true,
        )
        .unwrap_err();
    assert!(
        outer_err.message.contains("outer fail"),
        "{}",
        outer_err.message
    );
    assert_eq!(
        e.stamp(),
        stamp_mid,
        "`with nyx.transaction():` error must roll back Engine"
    );
    assert!(e.generation() > gen_mid);
    assert_eq!(e.saved_result_names(), vec!["keep_slot".to_string()]);
}

#[test]
fn atomic_transaction_disarms_on_pollable_and_disk_exports() {
    let dir = root("atomic_disarm");
    let mut e = Engine::new();
    let mut k = Kernel::new(
        &e,
        Limits::default(),
        Options {
            root: dir.clone(),
            worker: Some(PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))),
            on_print: None,
        },
    )
    .unwrap();
    go(&mut k, &mut e, MODEL).unwrap();

    let param_w = |eng: &mut Engine| -> f64 {
        let info = eng.call("project_info", &json!({})).unwrap();
        info["params"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == "w")
            .unwrap()["value"]
            .as_f64()
            .unwrap()
    };

    // 1. Disarms on mesh_build -> post-mesh Python failure keeps mutated param + mesh!
    let err_mesh = k
        .run_with_atomic(
            &mut e,
            "mesh_then_fail.nys",
            "nyx.set_param(name='w', value=0.45e-6)\nnyx.mesh_build()\nraise RuntimeError('post-mesh oops')",
            None,
            None,
            true,
            true,
        )
        .unwrap_err();
    assert!(
        err_mesh.message.contains("post-mesh oops"),
        "{}",
        err_mesh.message
    );
    assert!(
        (param_w(&mut e) - 0.45e-6).abs() < 1e-12,
        "mesh_build must disarm atomic rollback"
    );

    // 2. Disarms inside `with nyx.transaction():` on solve_run -> finished solve survives!
    let err_solve = k
        .run_with_atomic(
            &mut e,
            "solve_then_fail.nys",
            "with nyx.transaction():\n    nyx.set_param(name='w', value=0.55e-6)\n    nyx.solve_run(physics='ems')\n    raise RuntimeError('post-solve oops')",
            None,
            None,
            true,
            true,
        )
        .unwrap_err();
    assert!(
        err_solve.message.contains("post-solve oops"),
        "{}",
        err_solve.message
    );
    assert!(
        (param_w(&mut e) - 0.55e-6).abs() < 1e-12,
        "solve_run must disarm transaction"
    );
    assert!(
        e.result("ems").is_some(),
        "finished solve must survive post-solve error"
    );

    // 3. Disarms on disk-writing export (`project_save`) -> keeps param edit + written file
    let err_save = k
        .run_with_atomic(
            &mut e,
            "save_then_fail.nys",
            "nyx.set_param(name='w', value=0.65e-6)\nnyx.project_save(path='saved.nyx.json')\nraise RuntimeError('post-save oops')",
            None,
            None,
            true,
            true,
        )
        .unwrap_err();
    assert!(
        err_save.message.contains("post-save oops"),
        "{}",
        err_save.message
    );
    assert!(dir.join("saved.nyx.json").is_file());
    assert!(
        (param_w(&mut e) - 0.65e-6).abs() < 1e-12,
        "project_save must disarm atomic rollback"
    );

    // 4. Inline figure (no path) does NOT disarm atomic rollback
    let stamp_before_inline = e.stamp();
    let err_fig = k
        .run_with_atomic(
            &mut e,
            "inline_then_fail.nys",
            "nyx.set_param(name='w', value=0.75e-6)\nnyx.geometry_figure()\nraise RuntimeError('after inline fig')",
            None,
            None,
            true,
            true,
        )
        .unwrap_err();
    assert!(
        err_fig.message.contains("after inline fig"),
        "{}",
        err_fig.message
    );
    assert_eq!(
        e.stamp(),
        stamp_before_inline,
        "path-free inline figure must NOT disarm atomic rollback"
    );

    let _ = std::fs::remove_dir_all(&dir);
}
