// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end GUI application tests (extracted from `app.rs`).

use super::*;
use std::time::Duration;

fn app() -> App {
    let mut a = App::with_context(egui::Context::default());
    // a trial mesh is "slow" after 0.1 s of the wall clock; on a busy machine every one would be, so the tests that wait for a Ready size
    // would depend on the load. `a_slow_trial_mesh_pauses_the_preview` tests the slow branch on purpose.
    a.feedback.slow_limit = Some(f64::INFINITY);
    a
}

/// One headless frame. The texture changes of the frame (the font atlas) are cleared on purpose: egui asserts when a frame's output is
/// dropped with unapplied texture deltas, and no window is there to apply them.
fn frame(ctx: &egui::Context, run: impl FnMut(&mut egui::Ui)) {
    let mut out = ctx.run_ui(Default::default(), run);
    out.textures_delta.clear();
}

/// Processes finished jobs until nothing runs (or panics after `secs`).
fn wait_idle(a: &mut App, secs: u64) {
    let t0 = Instant::now();
    loop {
        a.poll();
        a.run_queued();
        if a.busy.is_none() && a.queued.is_none() && a.exports.is_empty() && a.deferred.is_empty() {
            return;
        }
        assert!(
            t0.elapsed() < Duration::from_secs(secs),
            "still busy after {secs} s: {:?}",
            a.busy
        );
        std::thread::sleep(Duration::from_millis(10));
    }
}

fn example(name_part: &str) -> usize {
    examples::list()
        .iter()
        .position(|e| e.path.to_string_lossy().contains(name_part))
        .unwrap_or_else(|| panic!("no example {name_part}"))
}

#[test]
fn a_new_simulation_starts_empty_and_can_be_set_up_and_solved() {
    let mut a = app();
    wait_idle(&mut a, 30);
    for physics in ["dfs", "sms", "ems"] {
        for three_d in [false, true] {
            let mut e = Engine::new();
            examples::blank(&mut e, physics, three_d)
                .unwrap_or_else(|err| panic!("{physics} 3d={three_d}: {err}"));
            let p = e.project();
            assert_eq!(p.active.as_deref(), Some(physics));
            assert!(
                p.physics.iter().all(|s| s.bcs.is_empty()),
                "no boundary conditions in a new project"
            );
            e.call("mesh_build", &json!({}))
                .unwrap_or_else(|err| panic!("{physics} 3d={three_d}: {err}"));
            assert_eq!(e.model().unwrap().mesh().dim(), if three_d { 3 } else { 2 });
        }
    }
    a.new_project("dfs", false, "test");
    wait_idle(&mut a, 30);
    assert!(a.results.is_empty() && a.doc.mesh.is_some() && a.project_path.is_none());
    // set up from scratch: plates on the left and right, then compute
    a.cmd("add_condition", json!({ "physics": "dfs", "on": "outer & plane(x = 0)", "kind": "potential", "params": { "value": 1.0 } }));
    a.cmd(
        "add_condition",
        json!({ "physics": "dfs", "on": "outer & plane(x = 1)", "kind": "ground" }),
    );
    a.compute();
    wait_idle(&mut a, 60);
    assert!(a.error.is_none(), "{:?}", a.error);
    assert_eq!(a.results.len(), 1);
}

#[test]
fn an_example_is_built_computed_and_shown() {
    let mut a = app();
    a.load_example(example("01_capacitor"));
    assert!(a.busy.is_some());
    wait_idle(&mut a, 30);
    assert!(a.doc.mesh.is_some(), "{:?}", a.error);
    a.compute();
    assert!(
        a.busy.is_some(),
        "compute started: {} / {:?}",
        a.status,
        a.error
    );
    wait_idle(&mut a, 60);
    assert!(a.error.is_none(), "{:?}", a.error);
    assert_eq!(a.results.len(), 1);
    assert!(a.status.contains("solved"), "{}", a.status);
    // the stage log of the run is part of the result
    assert!(
        a.results[0]
            .result
            .log
            .iter()
            .any(|l| l.contains("solving")),
        "{:?}",
        a.results[0].result.log
    );
}

#[test]
fn the_reduce_form_shows_the_numbers_of_the_engine_commands() {
    let mut a = app();
    a.load_example(example("15_soi_wire"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 60);
    assert!(a.error.is_none(), "{:?}", a.error);
    assert_eq!(a.results.len(), 1);
    let physics = a.results[0].physics.clone().unwrap();
    let sol = a.results[0].result.solutions[0].clone();
    let names: Vec<String> = sol.cell_fields.iter().map(|f| f.name.clone()).collect();
    let ex = names.iter().position(|n| n == "Ex").expect("a field Ex");
    let regions = a.engine.result_regions(&physics);
    let si = regions.iter().position(|r| r == "Si").expect("a region Si") + 1;
    // the integral of |Ex|^2 over the silicon: the line of the form carries the engine's number
    a.reduce.field = ex;
    a.reduce.quantity = 2;
    a.reduce.region = si;
    a.reduce_now("integrate");
    let want = a.engine.call("integrate", &json!({ "expr": { "op": "abs2", "args": ["Ex"] }, "physics": physics, "region": "Si" })).unwrap();
    assert_eq!(
        a.reduce.lines[0],
        format!(
            "integral of |Ex|² over Si = {}",
            crate::tabs::reduce_number(&want["value"])
        )
    );
    // the share of the whole vector in the silicon is the engine's `confinement` over the components `field` finds (Ex, Ey, Ez: a mode has the propagation component too)
    a.reduce_now("fraction");
    let conf = a
        .engine
        .call(
            "confinement",
            &json!({ "fields": ["Ex", "Ey", "Ez"], "physics": physics, "region": "Si" }),
        )
        .unwrap();
    assert_eq!(
        a.reduce.lines[0],
        format!(
            "share of |Ex, Ey, Ez|² in Si = {:.6}",
            conf["fraction"].as_f64().unwrap()
        )
    );
    // the largest squared modulus over the whole mesh, then the largest plain value (the mode of this example is real, so it has an order)
    a.reduce.region = 0;
    a.reduce_now("max");
    assert!(
        a.reduce.lines[0].starts_with("max of |Ex|² in the whole mesh = "),
        "{:?}",
        a.reduce.lines
    );
    a.reduce.quantity = 0;
    a.reduce_now("min");
    assert!(
        a.reduce.lines[0].starts_with("min of Ex in the whole mesh = "),
        "{:?}",
        a.reduce.lines
    );
    assert!(a.error.is_none(), "{:?}", a.error);
    // a formula in the box replaces the field and quantity: the line carries the number of the engine for the same text
    a.reduce.region = si;
    a.reduce.formula = "  eps_r * norm2(E)  ".into();
    a.reduce_now("integrate");
    let want = a
        .engine
        .call(
            "integrate",
            &json!({ "expr": "eps_r * norm2(E)", "physics": physics, "region": "Si" }),
        )
        .unwrap();
    assert_eq!(
        a.reduce.lines[0],
        format!(
            "integral of `eps_r * norm2(E)` over Si = {}",
            crate::tabs::reduce_number(&want["value"])
        )
    );
    // a formula that cannot be read is an error that names it, and no line is added
    let before = a.reduce.lines.len();
    a.reduce.formula = "abs2(Ex) +".into();
    a.reduce_now("integrate");
    assert!(a.error.is_some(), "a broken formula is reported");
    assert_eq!(a.reduce.lines.len(), before);
}
#[test]
fn a_compute_behind_a_running_job_waits_its_turn_and_a_newer_one_replaces_it() {
    let mut a = app();
    a.load_example(example("05_block"));
    assert!(a.busy.is_some());
    let first = a.job.as_ref().map(|j| j.0);
    a.engine.jobs().pause(); // the mesh job may be over already: nothing new starts, so the queue can be looked at
    a.compute(); // a job is running: the solve waits in the engine's queue behind it
    assert_eq!(a.waiting.len(), 1, "{} / {:?}", a.status, a.error);
    assert!(a.status.contains("queued"), "{}", a.status);
    let queued = a.waiting[0].id;
    assert_eq!(a.engine.jobs().info(queued).unwrap().position, Some(1));
    assert_eq!(
        a.job.as_ref().map(|j| j.0),
        first,
        "the running job is not replaced"
    );
    a.compute(); // a Compute that has not started is replaced by the newer one
    assert_eq!(a.waiting.len(), 1);
    assert_ne!(a.waiting[0].id, queued);
    a.rebuild_mesh(); // a mesh build still has its one slot
    assert!(a.queued.is_some());
    // the Queue panel lists what runs and what waits, and draws on a headless context
    a.show_queue = true;
    let ctx = a.ctx.clone();
    frame(&ctx, |ui| a.queue_panel(ui.ctx()));
    a.engine.jobs().resume();
    wait_idle(&mut a, 120);
    assert!(a.doc.mesh.is_some() && a.queued.is_none() && a.waiting.is_empty());
    assert!(
        !a.results.is_empty(),
        "the queued Compute ran when the first job ended and its result is on show"
    );
}

#[test]
fn a_refused_mesh_edit_cannot_leave_the_geometry_edit_applied() {
    let mut a = app();
    a.load_example(example("15_soi_wire"));
    wait_idle(&mut a, 30);
    let before = a.engine.project().clone();
    nyx_engine::geometry::set_param(&mut a.geom_edit, "w", &json!(6.0e-7)).unwrap();
    a.mesh_edit.h = -1.0;
    assert!(!a.push_edits(), "a negative element size is refused");
    assert_eq!(*a.engine.project(), before, "neither edit was applied");
    // every mesh field the window sends is accepted by the engine
    a.mesh_edit.h = 2.0e-7;
    a.mesh_edit.max_dev = Some(1.0e-9);
    a.mesh_edit.points_per_wavelength = Some(10.0);
    a.mesh_edit.pml_mode = nyx_engine::PmlModeRequest::Structured;
    assert!(a.push_edits(), "{:?}", a.error);
    assert_eq!(a.engine.project().mesh, a.mesh_edit);
    assert_eq!(a.engine.project().geometry, a.geom_edit);
}

#[test]
fn a_compute_that_waits_in_the_queue_can_be_cancelled_and_never_runs() {
    let mut a = app();
    a.load_example(example("05_block"));
    let running = a.job.as_ref().map(|j| j.0).unwrap();
    a.engine.jobs().pause(); // nothing new starts while the queue is looked at
    a.compute();
    let queued = a.waiting[0].id;
    a.cancel_waiting(queued);
    assert!(a.waiting.is_empty());
    assert_eq!(
        a.engine.jobs().info(queued).unwrap().state,
        nyx_engine::JobState::Cancelled
    );
    assert_eq!(
        a.job.as_ref().map(|j| j.0),
        Some(running),
        "the running job goes on"
    );
    a.engine.jobs().resume();
    wait_idle(&mut a, 60);
    assert!(a.results.is_empty(), "the cancelled Compute never ran");
    assert!(a.engine.jobs().log(queued).is_empty());
}

#[test]
fn a_message_of_a_background_task_does_not_clear_the_busy_state() {
    let mut a = app();
    a.load_example(example("01_capacitor"));
    let running = a.job.as_ref().map(|j| j.0).unwrap();
    a.tx.send((running + 100, Msg::NysDone(Err("background note".into()))))
        .unwrap();
    a.poll();
    assert!(matches!(a.nys.output, Some(Err(ref m)) if m == "background note"));
    assert!(
        a.busy.is_some() || a.job.is_none(),
        "only the running job's own end clears it"
    );
    wait_idle(&mut a, 30);
    assert!(a.busy.is_none() && a.job.is_none());
}

#[test]
fn push_edits_for_set_mesh_preserves_all_settings_fields() {
    let mut a = app();
    wait_idle(&mut a, 30);
    let m = &mut a.mesh_edit;
    m.h = 1.25e-7;
    m.sweep_axis = Some(nyx_engine::SweepAxis::Z);
    m.adapt_grade = Some(0.35);
    m.adapt_max_cells = Some(123_456);
    m.singular_edges = Some("quarter_point".to_string());
    m.quarter_point_xi = Some(0.31);
    m.corner_grading = true;
    m.target_tol = Some(2e-4);
    m.adapt_passes = Some(3);
    m.adapt_rel_tol = Some(5e-3);
    m.adapt_growth = Some(1.6);
    m.retain_amr_data = true;
    m.active_domains = Some(vec!["core".to_string()]);
    assert!(a.push_edits(), "push_edits failed: {:?}", a.error);
    assert_eq!(a.engine.project().mesh, a.mesh_edit);
}

#[test]
fn take_nys_done_preserves_child_workers() {
    let mut a = app();
    wait_idle(&mut a, 30);
    let ws = std::env::temp_dir().join(format!("nyx-nys-child-workers-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&ws);
    std::env::set_var("NYX_WORKSPACE", &ws);
    a.solve_in_child_processes();
    assert!(a.child_workers);

    let res = NysRunResult {
        engine: Box::new(Engine::new()),
        model: None,
        results: vec![],
        printed: vec![],
        value: Value::Null,
        calls: 0,
        seconds: 0.01,
        target_wf: None,
    };
    a.take_nys_done(Ok(res));
    std::env::remove_var("NYX_WORKSPACE");
    assert!(a.child_workers);
    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn a_long_solve_can_be_cancelled_and_earlier_results_stay() {
    let mut a = app();
    a.load_example(example("01_capacitor"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 60);
    assert_eq!(a.results.len(), 1);
    // a big 3D eigenfrequency problem on the same window
    a.load_example(example("05_block"));
    wait_idle(&mut a, 30);
    a.cmd(
        "set_mesh",
        json!({ "h": 0.05, "sweep": [{ "thickness": 6.0, "n": 80 }] }),
    );
    a.cmd(
        "set_physics_params",
        json!({ "physics": "sms", "params": { "solver": "iterative" } }),
    );
    a.cmd("set_study", json!({ "physics": "sms", "kind": "eigenfrequency", "params": { "n_modes": 6, "f_search": 0.0 }, "order": 2 }));
    // a boundary load belongs to the static study: the eigenfrequency study has only the clamp
    a.cmd("remove_condition", json!({ "physics": "sms", "index": 1 }));
    a.adopt();
    wait_idle(&mut a, 60);
    let kept = a.results.len();
    a.compute();
    assert!(a.busy.is_some(), "{} / {:?}", a.status, a.error);
    std::thread::sleep(Duration::from_millis(300));
    let t = Instant::now();
    a.cancel_job();
    wait_idle(&mut a, 90);
    assert!(
        t.elapsed() < Duration::from_secs(60),
        "cancelled after {:?}",
        t.elapsed()
    );
    assert!(
        a.status.contains("cancelled"),
        "{} / {:?}",
        a.status,
        a.error
    );
    assert!(a.error.is_none());
    assert_eq!(a.results.len(), kept, "a cancelled solve adds no result");
}

#[test]
fn a_project_saves_and_loads_again() {
    let mut a = app();
    a.load_example(example("06_wr90"));
    wait_idle(&mut a, 30);
    let path = std::env::temp_dir().join(format!("nyx-test-{}.nyx.json", std::process::id()));
    a.project_path = Some(path.clone());
    a.save_project(false);
    assert!(path.exists(), "{}", a.status);
    let mut b = app();
    b.load_project(&path);
    wait_idle(&mut b, 30);
    assert_eq!(a.engine.project().to_json(), b.engine.project().to_json());
    assert!(b.doc.mesh.is_some());
    let _ = std::fs::remove_file(&path);
}

/// A results file written by one window opens in another: the project, the mesh and the stored results are on show, with no solve.
/// A result on show says when it is stale (productivity plan P1): an unapplied edit of the Geometry tab, an edit the engine has taken, a
/// Study edit; looking at it differently (colormap, camera, field) is not a change of the model.
#[test]
fn a_result_on_show_says_when_the_model_changed() {
    let mut a = app();
    a.load_example(example("15_soi_wire"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    let i = a.current.expect("a result on show");
    assert_eq!(a.stale_reason(i), None);
    // the way it is drawn is not in the project, so no key moves
    let keys = a.engine.problem_keys();
    a.colormap = Colormap::Gray;
    a.vp.fit_token += 1;
    a.results[i].field = a.results[i].field.saturating_sub(1);
    assert_eq!(a.engine.problem_keys(), keys);
    assert_eq!(a.stale_reason(i), None);
    // an edit of the Geometry tab that was not applied: the engine does not know it yet, the window does
    nyx_engine::geometry::set_param(&mut a.geom_edit, "w", &json!(6.0e-7)).unwrap();
    assert_eq!(
        a.stale_reason(i),
        Some("Geometry edits are not applied yet")
    );
    // applied: now the engine says so
    assert!(a.push_edits(), "{:?}", a.error);
    assert_eq!(a.stale_reason(i), Some("Geometry changed since this solve"));
    // the band is drawn on a headless context without a panic, with the button to solve again
    let ctx = a.ctx.clone();
    frame(&ctx, |ui| {
        a.results_panel(ui);
        a.viewport_ui(ui);
    });
    // a Study edit (a wavelength) is a change of the problem of its physics
    let mut b = app();
    b.load_example(example("15_soi_wire"));
    wait_idle(&mut b, 30);
    b.compute();
    wait_idle(&mut b, 120);
    let j = b.current.expect("a result on show");
    assert_eq!(b.stale_reason(j), None);
    b.cmd("set_study", json!({ "physics": "ems", "kind": "modes", "params": { "freq": 190.0e12, "n_modes": 2, "n_target": 2.75 } }));
    assert_eq!(b.stale_reason(j), Some("Study changed since this solve"));
}

/// A sweep started from a workflow (UX plan U5): the points are jobs of the engine's queue that the chip and the popover show, each finished
/// point is recorded as a run of the experiment with the metrics of a Compute, and the window's own project is not touched.
#[test]
fn a_sweep_from_a_workflow_queues_its_points_and_records_each_as_a_run() {
    let mut a = app();
    let root = std::env::temp_dir().join(format!("nyx-sweep-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    a.attach_workspace(root.clone());
    assert!(a.shell.active(), "a workspace is attached");
    let path = examples::list()
        .into_iter()
        .find(|e| e.path.to_string_lossy().contains("15_soi_wire"))
        .unwrap()
        .path;
    a.new_draft("Sweep", crate::shell::Start::Example(path));
    wait_idle(&mut a, 60);
    let wid = a
        .shell
        .current_mut()
        .expect("the workflow is open")
        .id
        .clone();
    let before = a.engine.project().clone().to_json();
    let mut form = crate::sweepui::Form::default();
    (form.param, form.from, form.to, form.n) = ("w".into(), "4.5e-7".into(), "5.5e-7".into(), 3);
    a.start_sweep(&wid, &form);
    assert!(a.error.is_none(), "{:?}", a.error);
    // the engine's queue holds the points: the activity the chip draws is not idle, and says what runs
    let act = a.activity();
    assert!(!act.is_idle() && act.rows.len() <= 3, "{act:?}");
    assert!(act.chip_text().contains("point"), "{}", act.chip_text());
    let t0 = Instant::now();
    while a
        .sweep
        .as_ref()
        .is_some_and(|s| !(s.complete() && s.points.iter().all(|p| p.recorded)))
    {
        a.poll();
        assert!(
            t0.elapsed() < Duration::from_secs(120),
            "the sweep did not finish: {:?}",
            a.sweep.as_ref().map(|s| s.finished())
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    let s = a.sweep.as_ref().expect("the sweep");
    assert!(s.points.iter().all(|p| p.state == "done"), "{:?}", s.points);
    let runs = &a.shell.open[&wid].runs;
    assert_eq!(runs.len(), 3, "one run per point");
    let first = runs[0].metrics["eigenvalue_re"];
    let last = runs[2].metrics["eigenvalue_re"];
    assert!(runs.iter().all(
        |r| r.status == nyx_engine::facade::store::runs::RunStatus::Ok
            && r.metrics.contains_key("dofs")
    ));
    assert!(
        (first - last).abs() > 1e-6,
        "the widths differ, so the numbers do: {first} {last}"
    );
    assert!(a.activity().is_idle());
    assert_eq!(
        a.engine.project().clone().to_json(),
        before,
        "a sweep never changes the window's project"
    );
    let _ = std::fs::remove_dir_all(&root);
}

/// ADR 124: in a workflow a new result opens its tab and shows the field.
#[test]
fn a_new_result_opens_the_results_tab_with_the_field() {
    let mut a = app();
    let root = std::env::temp_dir().join(format!("nyx-results-tab-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    a.attach_workspace(root.clone());
    let path = examples::list()
        .into_iter()
        .find(|e| e.path.to_string_lossy().contains("02_cantilever"))
        .unwrap()
        .path;
    a.new_draft("Fresh", crate::shell::Start::Example(path));
    wait_idle(&mut a, 30);
    assert!(a.shell.active());
    assert_eq!(
        a.shell.current_mut().unwrap().tab,
        Tab::Geometry,
        "a workflow opens on its geometry"
    );
    a.shell_compute();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    assert!(!a.results.is_empty());
    assert!(a.show_results, "the field is on show");
    let w = a.shell.current_mut().unwrap();
    assert_eq!(
        w.tab,
        Tab::Results,
        "the tab of the result is open beside the field"
    );
    assert_eq!(w.sub, crate::shell::Sub::Main);
    let _ = std::fs::remove_dir_all(&root);
}

/// A click on the plot under the viewport (the mode strip) shows the solution nearest to the click, as the slider does.
#[test]
fn a_click_on_the_mode_plot_shows_that_mode() {
    let mut a = app();
    a.load_example(example("02_cantilever"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    let cur = a.current.expect("a result");
    // three solutions to choose from, whatever the study of the example
    let first = a.results[cur].sols[0].clone();
    a.results[cur].sols = vec![first.clone(), first.clone(), first];
    a.results[cur].sol = 0;
    let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(600.0, 360.0));
    let draw = |a: &mut App, events: Vec<egui::Event>| {
        let raw = egui::RawInput {
            screen_rect: Some(screen),
            events,
            ..Default::default()
        };
        let ctx = a.ctx.clone();
        let mut out = ctx.run_ui(raw, |ui| {
            egui::CentralPanel::default().show(ui, |ui| a.results_panel(ui));
        });
        out.textures_delta.clear();
    };
    draw(&mut a, vec![]);
    draw(&mut a, vec![]);
    // the plot fills the panel under the name line: click near its right edge, then near its left edge (inside the axis labels)
    let click = |a: &mut App, pos: egui::Pos2| {
        let button = |pressed| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: egui::Modifiers::NONE,
        };
        draw(a, vec![egui::Event::PointerMoved(pos), button(true)]);
        draw(a, vec![button(false)]);
        draw(a, vec![]);
    };
    click(&mut a, egui::pos2(560.0, 200.0));
    assert_eq!(
        a.results[cur].sol, 2,
        "a click at the right edge shows the last solution"
    );
    click(&mut a, egui::pos2(130.0, 200.0));
    assert_eq!(
        a.results[cur].sol, 0,
        "a click at the left edge shows the first solution"
    );
}

/// Review I-9: a result that was just computed is never stale, whichever way it was asked for (the plain window or a workflow, which
/// records the run and saves the model around the solve), for the physics of the examples that solve fast.
#[test]
fn a_result_just_computed_is_not_stale() {
    for name in [
        "03_heated_plate",
        "04_thermal_bar",
        "02_cantilever",
        "01_capacitor",
        "05_block_cantilever",
    ] {
        // the plain window
        let mut a = app();
        a.load_example(example(name));
        wait_idle(&mut a, 30);
        a.compute();
        wait_idle(&mut a, 120);
        assert!(a.error.is_none(), "{name}: {:?}", a.error);
        for i in 0..a.results.len() {
            assert_eq!(
                a.stale_reason(i),
                None,
                "{name}: result {i} of the plain window"
            );
        }
        // a workflow, as the scripted shots of the review ran it (`wf example N; compute; view result`)
        let mut b = app();
        let path = examples::list()
            .into_iter()
            .find(|e| e.path.to_string_lossy().contains(name))
            .unwrap()
            .path;
        b.new_draft("Fresh", crate::shell::Start::Example(path));
        wait_idle(&mut b, 30);
        b.shell_compute();
        wait_idle(&mut b, 120);
        assert!(b.error.is_none(), "{name}: {:?}", b.error);
        assert!(!b.results.is_empty(), "{name}: the workflow solved");
        b.show_results = true;
        let keys = b.engine.problem_keys();
        // whatever the frames do after the solve (saving the workflow, the run record, the page itself) must not move a key
        let ctx = b.ctx.clone();
        for _ in 0..12 {
            frame(&ctx, |ui| b.shell_ui(ui));
            b.poll();
            std::thread::sleep(Duration::from_millis(5));
        }
        assert_eq!(
            b.engine.problem_keys(),
            keys,
            "{name}: a frame after the solve moved a problem key"
        );
        for i in 0..b.results.len() {
            assert_eq!(
                b.stale_reason(i),
                None,
                "{name}: result {i} of a workflow, after twelve frames"
            );
        }
    }
}

/// P6: a result starts as exploratory, a passed convergence check makes it checked, the window draws the state, and the verdict is
/// written into the run record that solved it (the cantilever: its scalars move with the mesh, so a tight tolerance fails and a loose one
/// passes).
#[test]
fn the_window_shows_the_validated_state_and_a_check_goes_into_the_run() {
    use nyx_engine::validated::Validation;
    let mut b = app();
    let root = std::env::temp_dir().join(format!("nyx-validated-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    b.attach_workspace(root.clone());
    let path = examples::list()
        .into_iter()
        .find(|e| e.path.to_string_lossy().contains("02_cantilever"))
        .unwrap()
        .path;
    b.new_draft("Checked", crate::shell::Start::Example(path));
    wait_idle(&mut b, 30);
    b.shell_compute();
    wait_idle(&mut b, 120);
    assert!(b.error.is_none(), "{:?}", b.error);
    assert_eq!(b.engine.validated("sms").state, Validation::Exploratory);
    let ctx = b.ctx.clone();
    frame(&ctx, |ui| b.validated_line(ui));

    // a tolerance the cantilever misses: still exploratory, and the reason says the check did not pass
    b.conv_tol = 1e-9;
    b.check_convergence();
    wait_idle(&mut b, 120);
    assert!(b.error.is_none(), "{:?}", b.error);
    let v = b.engine.validated("sms");
    assert_eq!(v.state, Validation::Exploratory, "{v:?}");
    assert!(v.reason.contains("did not pass"), "{v:?}");

    b.conv_tol = 0.5;
    b.check_convergence();
    wait_idle(&mut b, 120);
    assert_eq!(b.engine.validated("sms").state, Validation::Checked);
    frame(&ctx, |ui| b.validated_line(ui));

    let live = b
        .shell
        .live_run
        .clone()
        .expect("the run whose result is on show");
    let runs = b.shell.open[&live.wf_id]
        .dir
        .as_ref()
        .expect("a workflow folder")
        .runs(&live.exp)
        .0;
    let run = runs.iter().find(|r| r.id == live.run).expect("the run");
    let c = run
        .convergence
        .as_ref()
        .expect("the verdict is in the run record");
    assert!(c.passed && c.tolerance == 0.5 && c.factor == 0.6, "{c:?}");

    // a mesh edit makes the result stale: nothing is claimed for it
    b.cmd("set_mesh", json!({ "h": 0.015 }));
    assert_eq!(b.engine.validated("sms").state, Validation::Exploratory);
    let _ = std::fs::remove_dir_all(&root);
}

/// A solve that comes back after the project changed again and was not kept by the engine is not shown as the run on screen.
#[test]
fn a_result_the_engine_did_not_keep_is_not_put_on_show() {
    let mut a = app();
    a.load_example(example("15_soi_wire"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 120);
    let before = a.results.len();
    a.take_solved(&json!({ "results": [{ "physics": "ems", "current": false, "stored": false }] }));
    assert_eq!(a.results.len(), before);
    assert!(a.status.contains("not kept"), "{}", a.status);
}

#[test]
fn a_results_file_opens_with_its_results_on_show() {
    let mut a = app();
    a.load_example(example("04_thermal_bar"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    let path = std::env::temp_dir().join(format!("nyx-test-{}.h5", std::process::id()));
    let v = a.cmd("export_results", json!({ "path": path.to_str().unwrap() }));
    assert!(v.is_some(), "{:?}", a.error);
    let mut b = app();
    b.open_path(path.clone());
    // opening returns at once: reading, meshing again and checking run on a job, nothing is on show yet
    assert!(b.busy.is_some(), "{} / {:?}", b.status, b.error);
    assert!(
        b.doc.mesh.is_none() && b.results.is_empty(),
        "the file is not opened yet when open_path returns"
    );
    wait_idle(&mut b, 30);
    assert!(b.error.is_none(), "{:?}", b.error);
    assert!(
        b.doc.mesh.is_some() && !b.results.is_empty(),
        "the results of the file are on show: mesh {} results {} status {}",
        b.doc.mesh.is_some(),
        b.results.len(),
        b.status
    );
    assert_eq!(a.engine.project().to_json(), b.engine.project().to_json());
    assert_eq!(b.tab, Tab::Results);
    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_file(path.with_extension("xdmf"));
}

/// Draws every tab of the inspector, the toolbar and the viewport for several examples on a headless egui context: a panic in a form
/// (a descriptor the window cannot draw, a project it cannot show) fails here.
#[test]
fn every_tab_draws_for_the_examples() {
    let mut a = app();
    for name in [
        "01_capacitor",
        "04_thermal_bar",
        "09_pml_slab",
        "15_soi_wire",
        "13_silicon_on_sapphire",
    ] {
        a.load_example(example(name));
        wait_idle(&mut a, 60);
        if !name.starts_with("13") {
            a.compute();
            wait_idle(&mut a, 120);
            assert!(a.error.is_none(), "{name}: {:?}", a.error);
        }
        for t in Tab::ALL {
            a.tab = t;
            if t == Tab::Results && a.results.is_empty() || t == Tab::Analysis && !a.has_analysis()
            {
                continue;
            }
            let ctx = a.ctx.clone();
            frame(&ctx, |ui| {
                a.inspector(ui);
                a.toolbar(ui);
                a.status_bar(ui);
                a.viewport_ui(ui);
                if a.show_results {
                    a.results_panel(ui);
                }
            });
        }
        // the mesh view with a condition being picked
        a.tab = Tab::Physics;
        a.show_results = false;
        a.picking = if a.bc_labels.is_empty() {
            None
        } else {
            Some(0)
        };
        let ctx = a.ctx.clone();
        frame(&ctx, |ui| {
            a.inspector(ui);
            a.viewport_ui(ui);
        });
    }
}

#[test]
fn the_window_checks_convergence_on_its_own_thread() {
    let mut a = app();
    a.load_example(example("06_wr90"));
    wait_idle(&mut a, 30);
    a.conv_tol = 5e-3;
    a.check_convergence();
    assert!(a.convergence_running());
    assert!(a.busy.is_some(), "the check is the running job");
    let t0 = Instant::now();
    while a.convergence_running() {
        a.poll();
        assert!(t0.elapsed() < Duration::from_secs(60), "no answer");
        std::thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(
        a.convergence.as_ref().map(|c| c["converged"].clone()),
        Some(json!(true)),
        "{:?} {:?}",
        a.convergence,
        a.error
    );
    a.tab = Tab::Study;
    let ctx = a.ctx.clone();
    frame(&ctx, |ui| a.inspector(ui));
}

/// A convergence check is a job of the window: it is the busy job, it can be cancelled and it leaves the results as they were.
#[test]
fn the_window_cancels_a_convergence_check() {
    let mut a = app();
    a.load_example(example("14_box_cavity"));
    wait_idle(&mut a, 30);
    a.cmd(
        "set_mesh",
        json!({ "h": 0.003, "sweep": [{ "domain_offset": 0, "n": 8, "thickness": 0.03 }] }),
    );
    a.mesh_edit = a.engine.project().mesh.clone();
    a.check_convergence();
    assert!(a.convergence_running());
    let t0 = Instant::now();
    while a
        .job
        .as_ref()
        .is_some_and(|j| j.1.status().stage.is_empty())
    {
        a.poll();
        assert!(
            t0.elapsed() < Duration::from_secs(60),
            "the check never reported a stage"
        );
        std::thread::sleep(Duration::from_millis(5));
    }
    a.cancel_job();
    assert!(
        a.job.as_ref().is_some_and(|j| j.1.status().cancelled),
        "the cancel is requested while the stage runs"
    );
    wait_idle(&mut a, 60);
    assert!(a.convergence.is_none(), "a cancelled check gives no answer");
    assert!(a.status.contains("cancelled"), "{}", a.status);
    assert!(a.error.is_none(), "{:?}", a.error);
}

/// Draws `n` frames of the shell (the workflow page on show), polling between them, for as long as `secs` at least.
fn frames(a: &mut App, n: usize, secs: f64) {
    let ctx = a.ctx.clone();
    let t0 = Instant::now();
    for _ in 0..n {
        frame(&ctx, |ui| a.shell_ui(ui));
        a.poll();
        std::thread::sleep(Duration::from_millis(5));
    }
    while t0.elapsed().as_secs_f64() < secs {
        frame(&ctx, |ui| a.shell_ui(ui));
        a.poll();
        std::thread::sleep(Duration::from_millis(10));
    }
}

/// Productivity plan P3: nothing starts a mesh, a solve or a run on its own. A workflow with a result is edited in every form the window has
/// that buffers an edit (the Geometry tab's element size, sizing, adaptive, absorbing layers and sweep of the mesh, and the sweep form of the
/// Build page) and frames are drawn long enough for every trial mesh and check to run: the engine holds the same mesh, no job was submitted,
/// no run was recorded, the result on show is still there, and nothing is busy. Run sweep and Compute are the only things that submit.
#[test]
fn editing_every_form_starts_nothing() {
    let mut a = app();
    let path = examples::list()
        .into_iter()
        .find(|e| e.path.to_string_lossy().contains("02_cantilever"))
        .unwrap()
        .path;
    a.new_draft("Fresh", crate::shell::Start::Example(path));
    wait_idle(&mut a, 30);
    a.shell_compute();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    assert!(!a.results.is_empty());
    {
        let w = a.shell.current_mut().expect("a workflow is open");
        w.sub = crate::shell::Sub::Main;
        // the Geometry tab has the form of the mesh (element size, sizing, adaptive, absorbing layers, sweep of the mesh); the Sweep form of the
        // Study tab comes last
        w.sweep.shown = false;
        w.tab = Tab::Geometry;
    }
    frames(&mut a, 3, 0.0);

    let jobs = a.engine.jobs().list().len();
    let mesh_key = a.engine.mesh_key();
    let model = a.engine.model().cloned().expect("the solve left a mesh");
    let project = a.engine.project().clone().to_json();
    let runs = a.shell.current_mut().unwrap().runs.len();
    let results = a.results.len();

    // every buffered edit of the Geometry tab, one after the other, each followed by frames that let the trial mesh and the check run
    type Edit = Box<dyn Fn(&mut App)>;
    let edits: Vec<Edit> = vec![
        Box::new(|a| a.mesh_edit.h *= 0.5),
        Box::new(|a| a.mesh_edit.physics_sizing = !a.mesh_edit.physics_sizing),
        Box::new(|a| a.mesh_edit.adapt_scale = Some(0.8)),
        Box::new(|a| {
            a.mesh_edit.pml_mode = match a.mesh_edit.resolved_pml_mode() {
                nyx_engine::PmlModeRequest::Inline => nyx_engine::PmlModeRequest::Structured,
                _ => nyx_engine::PmlModeRequest::Inline,
            };
            a.mesh_edit.structured_pml = None;
        }),
        Box::new(|a| {
            a.mesh_edit.sweep = Some(vec![nyx_engine::SweepLayer {
                thickness: 1.0,
                n: 4,
                domain_offset: 0,
                fill: None,
                regions: None,
            }])
        }),
        Box::new(|a| a.mesh_edit.h = -1.0),
        Box::new(|a| a.mesh_edit.h = 0.02),
    ];
    for edit in &edits {
        edit(&mut a);
        a.geometry_dirty = true;
        let ctx = a.ctx.clone();
        a.edits_changed(&ctx);
        frames(&mut a, 3, crate::feedback::REST.as_secs_f64() + 0.15);
        assert_eq!(
            a.engine.jobs().list().len(),
            jobs,
            "an edit submitted a job"
        );
        assert_eq!(
            a.engine.mesh_key(),
            mesh_key,
            "an edit that was not applied moved the mesh key"
        );
        assert!(
            a.engine.model().is_some_and(|m| Arc::ptr_eq(m, &model)),
            "an edit replaced the mesh"
        );
        assert_eq!(
            a.engine.project().clone().to_json(),
            project,
            "an edit reached the project without being applied"
        );
        assert!(
            a.busy.is_none() && a.job.is_none(),
            "an edit made the window busy"
        );
        assert_eq!(
            a.results.len(),
            results,
            "an edit cleared the result on show"
        );
    }

    // the frames really drew the Geometry tab and the trial mesh really ran (otherwise "nothing started" would prove nothing)
    for _ in 0..40 {
        if matches!(a.feedback.size, crate::feedback::SizeView::Ready(_)) {
            break;
        }
        frames(&mut a, 1, 0.05);
    }
    assert!(
        matches!(a.feedback.size, crate::feedback::SizeView::Ready(_)),
        "the last edit's trial mesh did not come back: {:?}",
        a.feedback.size
    );

    // the sweep form of the Build page: its values and its count changed, the plan redrawn; only Run sweep submits
    {
        let w = a.shell.current_mut().unwrap();
        w.tab = Tab::Study;
        w.sweep.shown = true;
        w.sweep.n = 9;
        w.sweep.from = "1e-3".into();
        w.sweep.to = "5e-3".into();
    }
    frames(&mut a, 5, 0.1);
    assert!(a.sweep.is_none(), "the sweep form started a sweep");
    assert_eq!(a.engine.jobs().list().len(), jobs);
    assert_eq!(
        a.shell.current_mut().unwrap().runs.len(),
        runs,
        "no run was recorded"
    );
}

/// A trial mesh that takes longer than the limit is shown as slow, and the preview waits for the person (no new trial mesh from the next edit).
#[test]
fn a_slow_trial_mesh_pauses_the_preview() {
    let mut a = app();
    a.feedback.slow_limit = Some(0.0); // every trial mesh counts as slow
    a.load_example(example("02_cantilever"));
    wait_idle(&mut a, 30);
    a.mesh_edit.h *= 0.6;
    a.geometry_dirty = true;
    let ctx = a.ctx.clone();
    // the trial mesh is asked for directly (an edit would wait for the rest first)
    a.start_size_preview();
    let t0 = Instant::now();
    while matches!(a.feedback.size, crate::feedback::SizeView::Pending) {
        a.poll();
        assert!(
            t0.elapsed() < Duration::from_secs(10),
            "no answer from the trial mesh"
        );
        std::thread::sleep(Duration::from_millis(2));
    }
    assert!(
        matches!(a.feedback.size, crate::feedback::SizeView::Slow(_)),
        "{:?}",
        a.feedback.size
    );
    // the next edit does not start another trial mesh on its own
    a.mesh_edit.h *= 0.9;
    a.edits_changed(&ctx);
    assert!(
        a.feedback.due_is_none(),
        "a paused preview asked for a trial mesh"
    );
}

/// The trial mesh of an edit comes back to the window, says how many cells the edit would mesh to, and is dropped when the edit moved on.
#[test]
fn the_size_of_an_edit_arrives_from_a_trial_mesh() {
    let mut a = app();
    a.load_example(example("02_cantilever"));
    wait_idle(&mut a, 30);
    a.mesh_edit.h *= 0.6;
    a.geometry_dirty = true;
    let ctx = a.ctx.clone();
    a.edits_changed(&ctx);
    assert!(a.feedback.problem.is_none());
    assert!(matches!(
        a.feedback.size,
        crate::feedback::SizeView::Pending
    ));
    a.start_size_preview();
    let t0 = Instant::now();
    while matches!(a.feedback.size, crate::feedback::SizeView::Pending) {
        a.poll();
        assert!(
            t0.elapsed() < Duration::from_secs(10),
            "no answer from the trial mesh"
        );
        std::thread::sleep(Duration::from_millis(2));
    }
    let crate::feedback::SizeView::Ready(p) = a.feedback.size.clone() else {
        panic!("{:?}", a.feedback.size)
    };
    assert!(
        p.cells > a.doc.mesh.as_ref().unwrap().n_cells() as u64,
        "a finer h means more cells: {p:?}"
    );
    assert!(crate::feedback::size_line(&p).contains("cells"));
    assert!(
        crate::feedback::cost_line(&p).contains("No cost estimate"),
        "no solve history in a test: {}",
        crate::feedback::cost_line(&p)
    );

    // an answer for an edit that has been replaced is dropped
    let old = a.feedback.generation;
    a.mesh_edit.h *= 0.9;
    let ctx = a.ctx.clone();
    a.edits_changed(&ctx);
    a.take_size(old, Ok(p));
    assert!(
        matches!(a.feedback.size, crate::feedback::SizeView::Pending),
        "{:?}",
        a.feedback.size
    );

    // a problem is shown at once, and no trial mesh is made of it
    a.mesh_edit.h = -1.0;
    a.edits_changed(&ctx);
    assert!(
        a.feedback
            .problem
            .as_deref()
            .is_some_and(|p| p.contains("element size")),
        "{:?}",
        a.feedback.problem
    );
}

/// The polarization of a new result is computed beside the frame and lands in the result view that holds that very result.
#[test]
fn the_polarization_arrives_after_the_result_and_only_for_the_result_it_was_made_from() {
    let mut a = app();
    a.load_example(example("06_wr90"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 120);
    let t0 = Instant::now();
    while !a.has_analysis() {
        a.poll();
        assert!(
            t0.elapsed() < Duration::from_secs(30),
            "the polarization never arrived: {:?}",
            a.status
        );
        std::thread::sleep(Duration::from_millis(5));
    }
    let want = a.engine.polarization("ems").unwrap().csv();
    let got = a.results[a.current.unwrap()]
        .analysis
        .as_ref()
        .unwrap()
        .csv();
    assert_eq!(
        got, want,
        "the window shows exactly what the engine command computes"
    );

    // an analysis that was made for another result is not put on this one
    let other = a.results[a.current.unwrap()].result.clone();
    a.results[a.current.unwrap()].analysis = None;
    let mut stale = (*other).clone();
    stale.seconds += 1.0;
    a.take_polarization(
        "ems",
        &Arc::new(stale),
        a.engine.polarization("ems").map_err(|e| e.to_string()),
    );
    assert!(
        !a.has_analysis(),
        "an analysis of another result must not be taken"
    );
}

/// Plan P3: the frame that takes a solve's result shows it and does nothing else that waits on a disk. The run record is written on a later
/// frame, one piece per frame (the record, then the dashboard refresh), the result on show is the one that is recorded, and a second solve
/// taken before the first record is written cannot be recorded under the first one's context.
#[test]
fn the_run_record_is_written_on_a_frame_after_the_result() {
    let mut a = app();
    let root =
        std::env::temp_dir().join(format!("nyx-deferred-record-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    a.attach_workspace(root.clone());
    let path = examples::list()
        .into_iter()
        .find(|e| e.path.to_string_lossy().contains("02_cantilever"))
        .unwrap()
        .path;
    a.new_draft("Fresh", crate::shell::Start::Example(path));
    wait_idle(&mut a, 30);
    a.shell_compute();
    let t0 = Instant::now();
    while a.results.is_empty() {
        a.poll();
        assert!(t0.elapsed() < Duration::from_secs(60), "no result");
        std::thread::sleep(Duration::from_millis(5));
    }
    // the frame that took the result queued the record and did not write it
    assert!(
        matches!(
            a.deferred.front(),
            Some(crate::shell::Deferred::Record { .. })
        ),
        "the record waits for a later frame (queued: {}, run ctx kept: {}, error {:?}, status {})",
        a.deferred.len(),
        a.shell.run.is_some(),
        a.error,
        a.status
    );
    assert!(
        a.shell.live_run.is_none() && a.shell.run.is_none(),
        "its context was taken with the result"
    );
    let runs = a.shell.current_mut().unwrap().runs.len();
    assert_eq!(runs, 0, "nothing written yet");
    // the next frames: the record, then the refresh of the dashboard (queued by the record), one piece each
    a.poll();
    assert!(
        a.shell.live_run.is_some(),
        "the record was written by the next poll"
    );
    assert!(
        matches!(
            a.deferred.front(),
            Some(crate::shell::Deferred::RefreshEntries)
        ),
        "the refresh is the next piece"
    );
    a.poll();
    assert!(a.deferred.is_empty());
    wait_idle(&mut a, 30);
    assert_eq!(
        a.shell.current_mut().unwrap().runs.len(),
        1,
        "exactly one run"
    );
    assert!(a.error.is_none(), "{:?}", a.error);
    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn picking_a_boundary_on_the_mesh_gives_a_selector() {
    let mut a = app();
    a.load_example(example("02_cantilever"));
    wait_idle(&mut a, 30);
    a.sync_rules();
    assert_eq!(a.bc_labels.len(), 2, "two conditions resolve on the mesh");
    assert!(a.rule_errors.is_empty(), "{:?}", a.rule_errors);
    let left = a.bc_labels[0].clone();
    let sugg = a.doc.model.as_ref().unwrap().suggest(&left);
    assert!(!sugg.is_empty(), "no selector for the left edge");
    for s in &sugg {
        assert_eq!(
            nyx_engine::facade::physics::LabelResolver::boundaries(
                a.doc.model.as_ref().unwrap().as_ref(),
                s
            )
            .unwrap(),
            left,
            "{s}"
        );
    }
}

// ------------------------------------------------------------- simulated-input E2E GUI tests

const E2E_SCREEN: egui::Vec2 = egui::vec2(1456.0, 819.0);

fn collect_shape_texts(
    clip: egui::Rect,
    shape: &egui::epaint::Shape,
    out: &mut Vec<(String, egui::Rect)>,
) {
    match shape {
        egui::epaint::Shape::Text(t) => {
            let r = t.visual_bounding_rect();
            if clip.intersects(r) && !t.galley.job.text.is_empty() {
                out.push((t.galley.job.text.clone(), r));
            }
        }
        egui::epaint::Shape::Vec(v) => {
            for s in v {
                collect_shape_texts(clip, s, out);
            }
        }
        _ => {}
    }
}

fn gui_frame_sized_scroll(
    a: &mut App,
    mut raw: egui::RawInput,
    screen: egui::Vec2,
    scroll_dy: f32,
) -> Vec<(String, egui::Rect)> {
    raw.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, screen));
    a.poll();
    a.run_queued();
    if a.rules_dirty {
        a.sync_rules();
    }
    let ctx = a.ctx.clone();
    let mut out = ctx.run_ui(raw, |ui| {
        if scroll_dy != 0.0 {
            ui.ctx().input_mut(|i| {
                i.smooth_scroll_delta.y += scroll_dy;
            });
        }
        let c = ui.ctx().clone();
        a.handle_global_shortcuts(&c);
        if a.shell.active() {
            egui::Panel::top("shell_menubar").show(ui, |ui| a.bar_ui(ui));
            a.shell_ui(ui);
        }
    });
    out.textures_delta.clear();
    let mut texts = Vec::new();
    for cs in &out.shapes {
        collect_shape_texts(cs.clip_rect, &cs.shape, &mut texts);
    }
    texts
}

fn gui_frame_sized(
    a: &mut App,
    raw: egui::RawInput,
    screen: egui::Vec2,
) -> Vec<(String, egui::Rect)> {
    gui_frame_sized_scroll(a, raw, screen, 0.0)
}

fn gui_frame(a: &mut App, raw: egui::RawInput) -> Vec<(String, egui::Rect)> {
    gui_frame_sized(a, raw, E2E_SCREEN)
}

fn gui_focusable_rects(a: &App) -> Vec<(egui::Id, egui::LayerId, egui::Rect)> {
    let candidates: Vec<(egui::Id, egui::LayerId, egui::Rect)> = a.ctx.viewport(|vp| {
        let mut v = Vec::new();
        for layer in vp.prev_pass.widgets.layer_ids() {
            for w in vp.prev_pass.widgets.get_layer(layer) {
                if w.enabled && w.sense.is_focusable() {
                    v.push((w.id, layer, w.rect));
                }
            }
        }
        v
    });
    candidates
        .into_iter()
        .filter(|(id, _, _)| egui::text_edit::TextEditState::load(&a.ctx, *id).is_some())
        .collect()
}

fn gui_find_text(texts: &[(String, egui::Rect)], needle: &str) -> Option<egui::Rect> {
    texts
        .iter()
        .rev()
        .find(|(t, _)| t == needle)
        .or_else(|| texts.iter().rev().find(|(t, _)| t.contains(needle)))
        .map(|(_, r)| *r)
}

fn gui_click_at(a: &mut App, pos: egui::Pos2) -> Vec<(String, egui::Rect)> {
    let mut down = egui::RawInput::default();
    down.events.push(egui::Event::PointerMoved(pos));
    down.events.push(egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Primary,
        pressed: true,
        modifiers: egui::Modifiers::NONE,
    });
    gui_frame(a, down);

    let mut up = egui::RawInput::default();
    up.events.push(egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Primary,
        pressed: false,
        modifiers: egui::Modifiers::NONE,
    });
    gui_frame(a, up);

    gui_frame(a, egui::RawInput::default());
    gui_frame(a, egui::RawInput::default())
}

fn gui_scroll_inspector(a: &mut App, dy: f32) -> Vec<(String, egui::Rect)> {
    let pos = egui::pos2(200.0, 500.0);
    let mut raw = egui::RawInput::default();
    raw.events.push(egui::Event::PointerMoved(pos));
    gui_frame_sized_scroll(a, raw, E2E_SCREEN, dy);
    gui_frame(a, egui::RawInput::default())
}

fn gui_click_text(a: &mut App, needle: &str) -> egui::Rect {
    let mut texts = gui_frame(a, egui::RawInput::default());
    if gui_find_text(&texts, needle).is_none() {
        texts = gui_scroll_inspector(a, -420.0);
    }
    if gui_find_text(&texts, needle).is_none() {
        texts = gui_scroll_inspector(a, 840.0);
    }
    let rect = gui_find_text(&texts, needle).unwrap_or_else(|| {
        let sample: Vec<&str> = texts.iter().map(|(t, _)| t.as_str()).collect();
        panic!("GUI text '{needle}' not found on screen; visible texts: {sample:?}");
    });
    gui_click_at(a, rect.center());
    rect
}

fn gui_click_combo_item(a: &mut App, item: &str) {
    let mut texts = gui_frame(a, egui::RawInput::default());
    if let Some(rect) = texts.iter().rev().find(|(t, _)| t == item).map(|(_, r)| *r) {
        gui_click_at(a, rect.center());
        return;
    }
    if gui_find_text(&texts, "Search materials…").is_some() {
        let mut raw = egui::RawInput::default();
        raw.events.push(egui::Event::Text(item.to_string()));
        texts = gui_frame(a, raw);
        if let Some(rect) = texts.iter().rev().find(|(t, _)| t == item).map(|(_, r)| *r) {
            gui_click_at(a, rect.center());
            return;
        }
    }
    let popup_pos = gui_find_text(&texts, "Diamond")
        .or_else(|| gui_find_text(&texts, "Fused silica"))
        .or_else(|| gui_find_text(&texts, "air"))
        .or_else(|| gui_find_text(&texts, "aluminium"))
        .unwrap_or_else(|| panic!("open material ComboBox popup not found while looking for '{item}'; texts={texts:?}"))
        .center();
    for _ in 0..16 {
        let mut raw = egui::RawInput::default();
        raw.events.push(egui::Event::PointerMoved(popup_pos));
        gui_frame_sized_scroll(a, raw, E2E_SCREEN, -200.0);
        texts = gui_frame(a, egui::RawInput::default());
        if let Some(rect) = texts.iter().rev().find(|(t, _)| t == item).map(|(_, r)| *r) {
            gui_click_at(a, rect.center());
            return;
        }
    }
    panic!("ComboBox item '{item}' not found after scrolling popup; texts={texts:?}");
}

fn gui_type_in_rect(a: &mut App, rect: egui::Rect, text: &str) {
    gui_click_at(a, rect.center());
    let mut raw = egui::RawInput::default();
    raw.events.push(egui::Event::Text(text.to_string()));
    gui_frame(a, raw);

    let mut enter = egui::RawInput::default();
    enter.events.push(egui::Event::Key {
        key: egui::Key::Enter,
        physical_key: Some(egui::Key::Enter),
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    });
    enter.events.push(egui::Event::Key {
        key: egui::Key::Enter,
        physical_key: Some(egui::Key::Enter),
        pressed: false,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    });
    gui_frame(a, enter);
}

fn gui_send_key(
    a: &mut App,
    key: egui::Key,
    modifiers: egui::Modifiers,
) -> Vec<(String, egui::Rect)> {
    let mut raw = egui::RawInput::default();
    raw.events.push(egui::Event::Key {
        key,
        physical_key: Some(key),
        pressed: true,
        repeat: false,
        modifiers,
    });
    gui_frame(a, raw);
    let mut up = egui::RawInput::default();
    up.events.push(egui::Event::Key {
        key,
        physical_key: Some(key),
        pressed: false,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    });
    gui_frame(a, up)
}

fn populate_seven_saved_workflows(root: &std::path::Path) -> (Vec<String>, String) {
    use nyx_engine::facade::store::{WorkflowDir, Workspace};
    std::fs::create_dir_all(root).unwrap();
    let mut ids = Vec::new();
    let mut sms_3d_id = String::new();
    let specs: [(&str, &str, bool); 7] = [
        ("wf1_cap_electrostatics", "dfs", false),
        ("wf2_cavity_resonator", "ems", true),
        ("wf3_waveguide_ems", "ems", false),
        ("wf4_thermal_plate", "dfs", false),
        ("wf5_beam_vibration", "sms", false),
        ("wf6_rib_coupler", "ems", false),
        ("wf7_cantilever_solid_3d", "sms", true),
    ];
    for (i, (title, phys, three_d)) in specs.iter().enumerate() {
        let wid = format!("wf0{}", i + 1);
        let spec = crate::examples::blank_json(phys, *three_d).unwrap();
        WorkflowDir::create_with(
            root,
            Some(&wid),
            title,
            "gui",
            &spec,
            nyx_engine::store_link::card_of,
        )
        .unwrap();
        if *phys == "sms" && *three_d {
            sms_3d_id = wid.clone();
        }
        ids.push(wid);
    }
    let mut ws = Workspace::open(root).unwrap();
    ws.settings.open_tabs = ids.clone();
    ws.save_settings().unwrap();
    (ids, sms_3d_id)
}

#[test]
fn e2e_gui_clicks_blank_to_soi_300nm() {
    let root = std::env::temp_dir().join(format!("nyx-e2e-soi300-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let (initial_tabs, _) = populate_seven_saved_workflows(&root);
    assert_eq!(initial_tabs.len(), 7);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());
    assert!(a.shell.active());
    assert_eq!(a.shell.tabs.len(), 7, "all 7 pre-populated tabs opened");

    // Render at 1456 x 819 and verify Settings and Search buttons in top_bar stay within [0.0, 1456.0]
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let settings_rect = gui_find_text(&texts, "Settings").expect("Settings button in top_bar");
    let search_rect =
        gui_find_text(&texts, "Search or run anything").expect("Search button in top_bar");
    assert!(
        settings_rect.min.x >= 0.0 && settings_rect.max.x <= 1456.0,
        "Settings rect {settings_rect:?} pushed outside [0, 1456] with 7 open tabs"
    );
    assert!(
        search_rect.min.x >= 0.0 && search_rect.max.x <= 1456.0,
        "Search rect {search_rect:?} pushed outside [0, 1456] with 7 open tabs"
    );

    // Also check at 900 x 600 that Settings and Search remain inside [0.0, 900.0]
    let texts_900 = gui_frame_sized(&mut a, egui::RawInput::default(), egui::vec2(900.0, 600.0));
    let settings_900 = gui_find_text(&texts_900, "Settings").expect("Settings at 900x600");
    let search_900 =
        gui_find_text(&texts_900, "Search or run anything").expect("Search at 900x600");
    assert!(
        settings_900.min.x >= 0.0 && settings_900.max.x <= 900.0,
        "Settings at 900x600: {settings_900:?}"
    );
    assert!(
        search_900.min.x >= 0.0 && search_900.max.x <= 900.0,
        "Search at 900x600: {search_900:?}"
    );
    gui_frame(&mut a, egui::RawInput::default());

    // Click '+' in top_bar to open the New workflow sheet
    gui_click_text(&mut a, "+");
    assert_eq!(a.shell.sheet, crate::shell::Sheet::New);

    // Click "Blank experiment", select ems and 2D, type "soi300_blank_gui" into the title field, click "Create workflow"
    gui_click_text(&mut a, "Blank experiment");
    gui_click_text(&mut a, "EM waves");
    gui_click_text(&mut a, "2D section");
    let modal_inputs: Vec<egui::Rect> = gui_focusable_rects(&a)
        .into_iter()
        .filter(|(_, layer, _)| layer.order == egui::Order::Foreground)
        .map(|(_, _, r)| r)
        .collect();
    assert!(
        !modal_inputs.is_empty(),
        "expected title TextEdit in New workflow modal"
    );
    gui_type_in_rect(&mut a, modal_inputs[0], "soi300_blank_gui");
    assert_eq!(a.shell.new.title, "soi300_blank_gui");

    gui_click_text(&mut a, "Create workflow");
    wait_idle(&mut a, 30);
    let wid = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected Workflow page, got {other:?}"),
    };
    assert_eq!(a.shell.open[&wid].title(), "soi300_blank_gui");
    assert_eq!(a.active().as_deref(), Some("ems"));

    // Click "+ parameter" on the default Nyxling 2D workflow and inspect frame-1 TextEdit rects & feedback layout stability
    let initial_params = a.geom_edit.params.len();
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let add_param_rect = gui_find_text(&texts, "+ parameter").expect("+ parameter button");
    // Click "+ parameter" (down + up -> frame 1 of the new parameter row!)
    let mut down = egui::RawInput::default();
    down.events
        .push(egui::Event::PointerMoved(add_param_rect.center()));
    down.events.push(egui::Event::PointerButton {
        pos: add_param_rect.center(),
        button: egui::PointerButton::Primary,
        pressed: true,
        modifiers: egui::Modifiers::NONE,
    });
    gui_frame(&mut a, down);
    let mut up = egui::RawInput::default();
    up.events.push(egui::Event::PointerButton {
        pos: add_param_rect.center(),
        button: egui::PointerButton::Primary,
        pressed: false,
        modifiers: egui::Modifiers::NONE,
    });
    gui_frame(&mut a, up);

    // Frame 1 with the newly added parameter row rendered (after egui Grid's initial sizing pass):
    gui_frame(&mut a, egui::RawInput::default());
    let texts_f1 = gui_frame(&mut a, egui::RawInput::default());
    let params_hdr_f1 = gui_find_text(&texts_f1, "Parameters").expect("Parameters heading");
    let add_param_f1 = gui_find_text(&texts_f1, "+ parameter").expect("+ parameter button");
    let features_hdr_f1 = gui_find_text(&texts_f1, "Features").expect("Features heading");
    let mut param_boxes_f1: Vec<egui::Rect> = gui_focusable_rects(&a)
        .into_iter()
        .map(|(_, _, r)| r)
        .filter(|r| {
            r.center().y > params_hdr_f1.max.y
                && r.center().y < add_param_f1.min.y
                && r.max.x < 700.0
        })
        .collect();
    param_boxes_f1.sort_by_key(|a| (a.center().y as i32 / 14, a.min.x as i32));
    assert_eq!(
        param_boxes_f1.len(),
        (initial_params + 1) * 2,
        "expected 2 boxes per parameter on frame 1: {param_boxes_f1:?}"
    );
    let last_pair = &param_boxes_f1[param_boxes_f1.len() - 2..];
    assert!(
        last_pair[0].width() >= 72.0,
        "frame-1 param_name width={}",
        last_pair[0].width()
    );
    assert!(
        last_pair[1].width() >= 104.0,
        "frame-1 param_val width={}",
        last_pair[1].width()
    );

    // Verify Parameters/Features y-positions shift by 0.0 px while feedback_tick transitions from Pending to Ready
    assert!(
        matches!(a.feedback.size, crate::feedback::SizeView::Pending),
        "expected Pending feedback: {:?}",
        a.feedback.size
    );
    let y_params_pending = params_hdr_f1.min.y;
    let y_features_pending = features_hdr_f1.min.y;
    std::thread::sleep(crate::feedback::REST + Duration::from_millis(30));
    let t0 = Instant::now();
    while !matches!(a.feedback.size, crate::feedback::SizeView::Ready(_)) {
        gui_frame(&mut a, egui::RawInput::default());
        assert!(
            t0.elapsed() < Duration::from_secs(10),
            "feedback never became Ready: {:?}",
            a.feedback.size
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    let texts_ready = gui_frame(&mut a, egui::RawInput::default());
    let y_params_ready = gui_find_text(&texts_ready, "Parameters").unwrap().min.y;
    let y_features_ready = gui_find_text(&texts_ready, "Features").unwrap().min.y;
    assert_eq!(
        y_params_ready - y_params_pending,
        0.0,
        "Parameters shifted vertically during feedback transition"
    );
    assert_eq!(
        y_features_ready - y_features_pending,
        0.0,
        "Features shifted vertically during feedback transition"
    );

    // Clear the default Nyxling 2D features and parameters with one click on "Clear all"
    gui_click_text(&mut a, "Clear all");
    assert!(
        a.geom_edit.features.is_empty(),
        "Clear all should remove default critter features"
    );
    assert!(
        a.geom_edit.params.is_empty(),
        "Clear all should remove default critter parameters"
    );

    // Add 2 parameters and set w = 500 nm (5e-7) and h_si = 300 nm (3e-7) while Parameters is visible
    gui_click_text(&mut a, "+ parameter");
    gui_click_text(&mut a, "+ parameter");
    assert_eq!(a.geom_edit.params.len(), 2);
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let params_hdr = gui_find_text(&texts, "Parameters").unwrap();
    let add_param = gui_find_text(&texts, "+ parameter").unwrap();
    let mut pboxes: Vec<egui::Rect> = gui_focusable_rects(&a)
        .into_iter()
        .map(|(_, _, r)| r)
        .filter(|r| {
            r.center().y > params_hdr.max.y && r.center().y < add_param.min.y && r.max.x < 700.0
        })
        .collect();
    pboxes.sort_by_key(|a| (a.center().y as i32 / 14, a.min.x as i32));
    assert_eq!(
        pboxes.len(),
        4,
        "expected 4 parameter boxes (2 rows x 2 cols): {pboxes:?}"
    );
    gui_type_in_rect(&mut a, pboxes[0], "w");
    gui_type_in_rect(&mut a, pboxes[1], "500 nm");
    gui_type_in_rect(&mut a, pboxes[2], "h_si");
    gui_type_in_rect(&mut a, pboxes[3], "300 nm");
    assert_eq!(a.geom_edit.params[0].name, "w");
    assert_eq!(
        a.geom_edit.params[0].value,
        nyx_engine::facade::geom::expr::Expr::Num(5e-7)
    );
    assert_eq!(a.geom_edit.params[1].name, "h_si");
    assert_eq!(
        a.geom_edit.params[1].value,
        nyx_engine::facade::geom::expr::Expr::Num(3e-7)
    );

    // Scroll down to Mesh section and set element size h (m) to "220 nm"
    for _ in 0..8 {
        let t = gui_frame(&mut a, egui::RawInput::default());
        if gui_find_text(&t, "adaptive mesh").is_some()
            && gui_find_text(&t, "element size h (m)").is_some()
        {
            break;
        }
        gui_scroll_inspector(&mut a, -220.0);
    }
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let h_label = gui_find_text(&texts, "element size h (m)").expect("element size h (m) label");
    let h_box = gui_focusable_rects(&a)
        .into_iter()
        .map(|(_, _, r)| r)
        .find(|r| {
            (r.center().y - h_label.center().y).abs() < 12.0 && r.min.x >= h_label.max.x - 4.0
        })
        .expect("mesh_h TextEdit");
    gui_type_in_rect(&mut a, h_box, "220 nm");
    assert!(
        (a.mesh_edit.h - 2.2e-7).abs() < 1e-18,
        "mesh_edit.h = {}",
        a.mesh_edit.h
    );

    // Enable physics_sizing + adaptive mesh (0.85)
    gui_click_text(&mut a, "size the mesh from the physics");
    assert!(a.mesh_edit.physics_sizing);
    gui_click_text(&mut a, "adaptive mesh");
    assert_eq!(a.mesh_edit.adapt_scale, Some(1.0));
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let sf_label = gui_find_text(&texts, "size factor").expect("size factor label");
    let sf_box = gui_focusable_rects(&a)
        .into_iter()
        .map(|(_, _, r)| r)
        .find(|r| {
            (r.center().y - sf_label.center().y).abs() < 12.0 && r.min.x >= sf_label.max.x - 4.0
        })
        .expect("adapt_s TextEdit");
    gui_type_in_rect(&mut a, sf_box, "0.85");
    assert_eq!(a.mesh_edit.adapt_scale, Some(0.85));
    assert!(
        a.geom_edit.features.is_empty(),
        "features already cleared before adding custom waveguide rectangles"
    );

    // Build the 3 rectangles: r_box, r_clad, r_si via GUI clicks/edits
    let rect_specs = [
        ("r_box", ["-2e-6", "-2e-6"], ["2e-6", "0"]),
        ("r_clad", ["-2e-6", "0"], ["2e-6", "2e-6"]),
        ("r_si", ["-w/2", "0"], ["w/2", "h_si"]),
    ];
    for (fname, min_xz, max_xz) in rect_specs {
        for _ in 0..8 {
            let t = gui_frame(&mut a, egui::RawInput::default());
            if let Some(btn) = t
                .iter()
                .find(|(s, r)| s == "+ add feature" && r.max.x < 700.0)
                .map(|(_, r)| *r)
            {
                if btn.min.y >= 245.0 && btn.max.y <= E2E_SCREEN.y - 24.0 {
                    break;
                }
                gui_scroll_inspector(&mut a, if btn.min.y < 245.0 { 220.0 } else { -220.0 });
            } else {
                gui_scroll_inspector(&mut a, -220.0);
            }
        }
        gui_click_text(&mut a, "+ add feature");
        gui_click_text(&mut a, "Rect");

        for _ in 0..8 {
            let t = gui_frame(&mut a, egui::RawInput::default());
            let name_y = t
                .iter()
                .filter(|(s, r)| s == "name" && r.max.x < 700.0)
                .map(|(_, r)| r.min.y)
                .max_by(|x, y| x.partial_cmp(y).unwrap());
            let max_y = t
                .iter()
                .filter(|(s, _)| s == "max (x, z)")
                .map(|(_, r)| r.max.y)
                .max_by(|x, y| x.partial_cmp(y).unwrap());
            match (name_y, max_y) {
                (Some(ny), Some(my)) if ny >= 245.0 && my <= E2E_SCREEN.y - 24.0 => break,
                (Some(ny), _) if ny < 245.0 => {
                    gui_scroll_inspector(&mut a, 220.0);
                }
                _ => {
                    gui_scroll_inspector(&mut a, -220.0);
                }
            }
        }

        let texts = gui_frame(&mut a, egui::RawInput::default());
        let name_lbl = texts
            .iter()
            .filter(|(t, r)| t == "name" && r.max.x < 700.0)
            .map(|(_, r)| *r)
            .max_by(|a, b| a.center().y.partial_cmp(&b.center().y).unwrap())
            .expect("name label in Rect feature");
        let fboxes: Vec<egui::Rect> = gui_focusable_rects(&a)
            .into_iter()
            .map(|(_, _, r)| r)
            .filter(|r| r.max.x < 700.0 && r.min.y >= 245.0 && r.max.y <= E2E_SCREEN.y - 8.0)
            .collect();
        let name_box = fboxes
            .iter()
            .copied()
            .find(|r| {
                (r.center().y - name_lbl.center().y).abs() < 12.0 && r.min.x >= name_lbl.max.x - 4.0
            })
            .expect("feat_name box");
        gui_type_in_rect(&mut a, name_box, fname);

        let texts = gui_frame(&mut a, egui::RawInput::default());
        let min_lbl = texts
            .iter()
            .filter(|(t, _)| t == "min (x, z)")
            .map(|(_, r)| *r)
            .max_by(|a, b| a.center().y.partial_cmp(&b.center().y).unwrap())
            .expect("min (x, z) label");
        let max_lbl = texts
            .iter()
            .filter(|(t, _)| t == "max (x, z)")
            .map(|(_, r)| *r)
            .max_by(|a, b| a.center().y.partial_cmp(&b.center().y).unwrap())
            .expect("max (x, z) label");
        let fboxes: Vec<egui::Rect> = gui_focusable_rects(&a)
            .into_iter()
            .map(|(_, _, r)| r)
            .filter(|r| r.max.x < 700.0 && r.min.y >= 245.0 && r.max.y <= E2E_SCREEN.y - 8.0)
            .collect();
        let mut min_boxes: Vec<egui::Rect> = fboxes
            .iter()
            .copied()
            .filter(|r| {
                (r.center().y - min_lbl.center().y).abs() < 12.0 && r.min.x >= min_lbl.max.x - 4.0
            })
            .collect();
        min_boxes.sort_by(|a, b| a.min.x.partial_cmp(&b.min.x).unwrap());
        let mut max_boxes: Vec<egui::Rect> = fboxes
            .iter()
            .copied()
            .filter(|r| {
                (r.center().y - max_lbl.center().y).abs() < 12.0 && r.min.x >= max_lbl.max.x - 4.0
            })
            .collect();
        max_boxes.sort_by(|a, b| a.min.x.partial_cmp(&b.min.x).unwrap());
        assert_eq!(
            min_boxes.len(),
            2,
            "expected 2 min (x, z) boxes for {fname}"
        );
        assert_eq!(
            max_boxes.len(),
            2,
            "expected 2 max (x, z) boxes for {fname}"
        );

        gui_type_in_rect(&mut a, min_boxes[0], min_xz[0]);
        gui_type_in_rect(&mut a, min_boxes[1], min_xz[1]);
        gui_type_in_rect(&mut a, max_boxes[0], max_xz[0]);
        gui_type_in_rect(&mut a, max_boxes[1], max_xz[1]);

        // Collapse this Rect feature header so the inspector stays compact for the next feature
        let texts = gui_frame(&mut a, egui::RawInput::default());
        let hdr_rect = texts
            .iter()
            .filter(|(t, r)| t == fname && r.max.x < 700.0)
            .map(|(_, r)| *r)
            .next()
            .unwrap_or_else(|| panic!("feature header '{fname}' not found"));
        gui_click_at(&mut a, hdr_rect.center());
    }

    // Add Overlay feature and name the 3 regions BOX, Clad, Si
    for _ in 0..8 {
        let t = gui_frame(&mut a, egui::RawInput::default());
        if let Some(btn) = t
            .iter()
            .find(|(s, r)| s == "+ add feature" && r.max.x < 700.0)
            .map(|(_, r)| *r)
        {
            if btn.min.y >= 245.0 && btn.max.y <= E2E_SCREEN.y - 24.0 {
                break;
            }
            gui_scroll_inspector(&mut a, if btn.min.y < 245.0 { 220.0 } else { -220.0 });
        } else {
            gui_scroll_inspector(&mut a, -220.0);
        }
    }
    gui_click_text(&mut a, "+ add feature");
    let mut texts = gui_frame(&mut a, egui::RawInput::default());
    if !texts.iter().any(|(t, _)| t == "Overlay") {
        let popup_pos = gui_find_text(&texts, "Rect")
            .or_else(|| gui_find_text(&texts, "Profiles"))
            .expect("ComboBox popup open with Profiles/Rect")
            .center();
        let mut raw = egui::RawInput::default();
        raw.events.push(egui::Event::PointerMoved(popup_pos));
        gui_frame_sized_scroll(&mut a, raw, E2E_SCREEN, -260.0);
        texts = gui_frame(&mut a, egui::RawInput::default());
    }
    let ov_rect = texts
        .iter()
        .rev()
        .find(|(t, _)| t == "Overlay")
        .map(|(_, r)| *r)
        .unwrap_or_else(|| panic!("exact 'Overlay' item not found; texts={texts:?}"));
    gui_click_at(&mut a, ov_rect.center());
    assert_eq!(
        a.geom_edit.features.len(),
        4,
        "expected 3 Rects + 1 Overlay"
    );
    // Ensure the Overlay region rows sit inside the visible ScrollArea below the tab bar/header
    for _ in 0..8 {
        let texts = gui_frame(&mut a, egui::RawInput::default());
        if let Some(add_reg) = texts
            .iter()
            .find(|(t, r)| t == "+ region" && r.max.x < 700.0)
            .map(|(_, r)| *r)
        {
            if add_reg.min.y >= 360.0 && add_reg.max.y <= E2E_SCREEN.y - 8.0 {
                break;
            }
            let dy = if add_reg.min.y < 360.0 { 220.0 } else { -220.0 };
            gui_scroll_inspector(&mut a, dy);
        } else {
            gui_scroll_inspector(&mut a, -220.0);
        }
    }
    let mut all_boxes: Vec<egui::Rect> = gui_focusable_rects(&a)
        .into_iter()
        .map(|(_, _, r)| r)
        .filter(|r| r.max.x < 700.0 && r.min.y >= 245.0 && r.max.y <= E2E_SCREEN.y)
        .collect();
    all_boxes.sort_by(|a, b| a.center().y.partial_cmp(&b.center().y).unwrap());
    assert!(
        all_boxes.len() >= 3,
        "expected at least 3 region name boxes in Overlay: {all_boxes:?}"
    );
    let rboxes = &all_boxes[all_boxes.len() - 3..];
    gui_type_in_rect(&mut a, rboxes[0], "BOX");
    gui_type_in_rect(&mut a, rboxes[1], "Clad");
    gui_type_in_rect(&mut a, rboxes[2], "Si");

    // Click "Build mesh"
    for _ in 0..8 {
        let t = gui_frame(&mut a, egui::RawInput::default());
        if gui_find_text(&t, "Build mesh").is_some() {
            break;
        }
        gui_scroll_inspector(&mut a, -220.0);
    }
    gui_click_text(&mut a, "Build mesh");
    wait_idle(&mut a, 60);
    assert!(a.error.is_none(), "mesh build error: {:?}", a.error);
    assert!(a.doc.mesh.is_some());

    // Click "Materials" pill and assign silica / silica / silicon
    gui_click_text(&mut a, "Materials");
    assert_eq!(a.shell.open[&wid].tab, Tab::Materials);
    // Reset ScrollArea to top of Materials if needed before clicking "apply material..."
    if gui_find_text(
        &gui_frame(&mut a, egui::RawInput::default()),
        "apply material...",
    )
    .is_none()
    {
        gui_scroll_inspector(&mut a, 800.0);
    }
    gui_click_text(&mut a, "apply material...");
    gui_click_combo_item(&mut a, "silica");
    let mut texts = gui_frame(&mut a, egui::RawInput::default());
    if !texts.iter().any(|(t, r)| t == "Si" && r.max.x < 700.0) {
        texts = gui_scroll_inspector(&mut a, -350.0);
    }
    let si_label = texts
        .iter()
        .filter(|(t, r)| t == "Si" && r.max.x < 700.0)
        .map(|(_, r)| *r)
        .next()
        .expect("Si region label in Materials tab");
    let si_combo = texts
        .iter()
        .filter(|(t, r)| {
            t == "silica"
                && (r.center().y - si_label.center().y).abs() < 12.0
                && r.min.x > si_label.max.x
        })
        .map(|(_, r)| *r)
        .next()
        .expect("Si material combo");
    gui_click_at(&mut a, si_combo.center());
    gui_click_combo_item(&mut a, "silicon");

    // Click the "Study" tab of the left panel
    gui_click_text(&mut a, "Study");
    assert_eq!(a.shell.open[&wid].tab, Tab::Study);

    // Set wavelength 1550 nm (freq ≈ 193.414e12), n_target = 2.85, n_modes = 4, P2
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let lam_lbl = gui_find_text(&texts, "λ₀ [m]").expect("wavelength helper label");
    let lam_box = gui_focusable_rects(&a)
        .into_iter()
        .map(|(_, _, r)| r)
        .find(|r| {
            (r.center().y - lam_lbl.center().y).abs() < 12.0 && r.min.x >= lam_lbl.max.x - 4.0
        })
        .expect("wavelength lambda0 TextEdit");
    gui_type_in_rect(&mut a, lam_box, "1550 nm");
    let freq = a.engine.project().spec("ems").unwrap().study.params["freq"]
        .as_f64()
        .unwrap();
    assert!((freq - 299_792_458.0 / 1.55e-6).abs() < 1e6, "freq={freq}");

    let texts = gui_frame(&mut a, egui::RawInput::default());
    let nt_lbl = gui_find_text(&texts, "Effective index near").expect("Effective index near label");
    let nt_box = gui_focusable_rects(&a)
        .into_iter()
        .map(|(_, _, r)| r)
        .find(|r| (r.center().y - nt_lbl.center().y).abs() < 12.0 && r.min.x >= nt_lbl.max.x - 4.0)
        .expect("n_target TextEdit");
    gui_type_in_rect(&mut a, nt_box, "2.85");
    assert_eq!(
        a.engine.project().spec("ems").unwrap().study.params["n_target"].as_f64(),
        Some(2.85)
    );

    // Number of modes starts at default 4 in ems modes study; also click P2
    gui_click_text(&mut a, "P2");
    assert_eq!(a.engine.project().spec("ems").unwrap().order, 2);
    let n_modes = a
        .engine
        .project()
        .spec("ems")
        .unwrap()
        .study
        .params
        .get("n_modes")
        .and_then(Value::as_i64)
        .unwrap_or(4);
    assert_eq!(n_modes, 4);

    // Press F5 and wait for solve
    gui_send_key(&mut a, egui::Key::F5, egui::Modifiers::NONE);
    assert!(
        a.busy.is_some(),
        "F5 started solve: {} / {:?}",
        a.status,
        a.error
    );
    wait_idle(&mut a, 120);
    frames(&mut a, 4, 0.05);
    assert!(a.error.is_none(), "solve error: {:?}", a.error);
    assert_eq!(a.results.len(), 1);
    let sols = &a.results[0].sols;
    assert_eq!(sols.len(), 4, "expected 4 modes");
    let te0 = sols[0].neff.expect("TE0 neff").0;
    let tm0 = sols[1].neff.expect("TM0 neff").0;
    assert!(
        (te0 - 2.67175).abs() < 1e-4,
        "TE0 n_eff = {te0}, expected 2.67175 ± 1e-4"
    );
    assert!(
        (tm0 - 2.33382).abs() < 1e-4,
        "TM0 n_eff = {tm0}, expected 2.33382 ± 1e-4"
    );

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn e2e_gui_draft_tab_switch_and_ctrl_w_isolation() {
    let root = std::env::temp_dir().join(format!("nyx-e2e-draft-iso-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let (_, sms_id) = populate_seven_saved_workflows(&root);
    {
        let mut ws = nyx_engine::facade::store::Workspace::open(&root).unwrap();
        ws.settings.open_tabs = vec![sms_id.clone()];
        ws.save_settings().unwrap();
    }

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());

    // Open the saved 3D sms workflow tab and record its spec on disk
    a.show_workflow(&sms_id);
    wait_idle(&mut a, 30);
    assert_eq!(a.active().as_deref(), Some("sms"));
    assert_eq!(a.doc.mesh.as_ref().map(|m| m.dim), Some(3));
    let sms_spec_path = a.shell.open[&sms_id].dir.as_ref().unwrap().spec_path("e1");
    let sms_spec_before = std::fs::read_to_string(&sms_spec_path).unwrap();

    // Create an unsaved 2D ems draft via the GUI ('+' in top_bar -> Blank experiment -> Create workflow)
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let top_plus = texts
        .iter()
        .filter(|(t, r)| t == "+" && r.center().y < 85.0)
        .map(|(_, r)| *r)
        .next()
        .expect("'+' button in top_bar");
    gui_click_at(&mut a, top_plus.center());
    assert_eq!(a.shell.sheet, crate::shell::Sheet::New);
    gui_click_text(&mut a, "Blank experiment");
    gui_click_text(&mut a, "2D section");
    let modal_inputs: Vec<egui::Rect> = gui_focusable_rects(&a)
        .into_iter()
        .filter(|(_, layer, _)| layer.order == egui::Order::Foreground)
        .map(|(_, _, r)| r)
        .collect();
    gui_type_in_rect(&mut a, modal_inputs[0], "Draft2DEms");
    gui_click_text(&mut a, "Create workflow");
    wait_idle(&mut a, 30);

    let draft_id = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected draft workflow page, got {other:?}"),
    };
    assert!(
        a.shell.open[&draft_id].dir.is_none(),
        "draft has no folder on disk yet"
    );
    assert_eq!(a.active().as_deref(), Some("ems"));
    assert_eq!(a.doc.mesh.as_ref().map(|m| m.dim), Some(2));

    // Click the saved 3D sms tab in top_bar
    gui_click_text(&mut a, "wf7_cantilever_solid_…");
    wait_idle(&mut a, 30);
    assert_eq!(a.shell.page, crate::shell::Page::Workflow(sms_id.clone()));
    assert_eq!(a.shell.loaded, Some((sms_id.clone(), "e1".into())));
    assert_eq!(a.active().as_deref(), Some("sms"));
    assert_eq!(a.doc.mesh.as_ref().map(|m| m.dim), Some(3));

    // Click back to the unsaved 2D ems draft tab in top_bar
    gui_click_text(&mut a, "Draft2DEms");
    wait_idle(&mut a, 30);
    assert_eq!(a.shell.page, crate::shell::Page::Workflow(draft_id.clone()));
    assert_eq!(a.shell.loaded, Some((draft_id.clone(), "e1".into())));
    assert_eq!(
        a.active().as_deref(),
        Some("ems"),
        "2D ems draft must not be overwritten by 3D sms model"
    );
    assert_eq!(
        a.doc.mesh.as_ref().map(|m| m.dim),
        Some(2),
        "doc must not hold the 3D mesh after switching back to 2D draft"
    );
    assert!(
        a.shell.open[&draft_id].dir.is_none(),
        "switching back without edits keeps draft unsaved"
    );

    // Modify the draft via GUI click ("+ parameter") and flush: creates its own folder while leaving 3D sms untouched
    gui_click_text(&mut a, "+ parameter");
    a.flush();
    assert!(
        a.shell.open[&draft_id].dir.is_some(),
        "modifying the draft creates its own folder"
    );
    let sms_spec_after = std::fs::read_to_string(&sms_spec_path).unwrap();
    assert_eq!(
        sms_spec_after, sms_spec_before,
        "saved 3D sms workflow on disk must remain completely untouched"
    );

    // Send Ctrl+W and assert the newly active tab immediately reloads its own project and mesh
    gui_send_key(&mut a, egui::Key::W, egui::Modifiers::COMMAND);
    wait_idle(&mut a, 30);
    assert!(!a.shell.tabs.contains(&draft_id));
    let active_after_close = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected remaining workflow tab active after Ctrl+W, got {other:?}"),
    };
    assert_eq!(
        a.shell.loaded,
        Some((active_after_close.clone(), "e1".into()))
    );
    assert!(
        a.doc.mesh.is_some(),
        "remaining tab reloaded its mesh after Ctrl+W"
    );

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn e2e_gui_nys_script_sheet_check_run_and_param_units() {
    let root = std::env::temp_dir().join(format!("nyx-e2e-nys-sheet-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());
    a.new_draft(
        "soi300_script_wf",
        crate::shell::Start::Blank {
            physics: "ems".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);
    let wid = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected workflow page, got {other:?}"),
    };

    // Test Ctrl+Shift+R opens the ScriptSheet modal, then close it
    gui_send_key(
        &mut a,
        egui::Key::R,
        egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
    );
    assert!(a.nys.open, "Ctrl+Shift+R should open ScriptSheet");
    a.nys.open = false;

    // Click "Script" in the bar: the dock opens
    gui_click_text(&mut a, "Script");
    assert!(
        a.nys.open,
        "Clicking 'Script' in the bar opens the script dock"
    );

    // Put the exact 15-command soi300_by_script.nys script into the script editor
    let script = "\
c0 = 299792458.0
f0 = c0 / 1.55e-6
nyx.project_new(title=\"soi300_by_script\", dim=2, h=2.2e-7)
nyx.set_param(name=\"w\", value=5.0e-7)
nyx.set_param(name=\"h_si\", value=3.0e-7)
nyx.add_rect(name=\"r_box\", min=[-2.0e-6, -2.0e-6], max=[2.0e-6, 0.0])
nyx.add_rect(name=\"r_clad\", min=[-2.0e-6, 0.0], max=[2.0e-6, 2.0e-6])
nyx.add_rect(name=\"r_si\", min=[\"-w/2\", \"0\"], max=[\"w/2\", \"h_si\"])
nyx.add_overlay(name=\"regions\", regions=[
{\"name\": \"BOX\", \"input\": \"r_box\"},
{\"name\": \"Clad\", \"input\": \"r_clad\"},
{\"name\": \"Si\", \"input\": \"r_si\"},
])
nyx.add_physics(physics=\"ems\", order=2, study=\"modes\", study_params={\"freq\": f0, \"n_target\": 2.85, \"n_modes\": 4})
nyx.set_material(physics=\"ems\", region=\"BOX\", material=\"silica\")
nyx.set_material(physics=\"ems\", region=\"Clad\", material=\"silica\")
nyx.set_material(physics=\"ems\", region=\"Si\", material=\"silicon\")
nyx.set_mesh(h=2.2e-7, physics_sizing=True, adapt_scale=0.85)
nyx.mesh_build()
nyx.solve_run()
nyx.result_info(physics=\"ems\")
";
    a.nys.code = script.to_string();
    gui_frame(&mut a, egui::RawInput::default());

    // Click "Check" and assert check_msg is Ok
    gui_click_text(&mut a, "Check");
    assert!(
        matches!(&a.nys.check_msg, Some(Ok(msg)) if msg.contains("Static check passed")),
        "expected static check Ok, got {:?}",
        a.nys.check_msg
    );

    // Click "Run script": destructive script opens confirmation modal first, then "Replace current workflow" runs it
    gui_click_text(&mut a, "Run script");
    assert!(
        a.nys.confirm_destructive.is_some(),
        "destructive nyx.project_new script must open confirmation dialog"
    );
    assert!(!a.nys.running, "script must not run before confirmation");
    gui_frame(&mut a, egui::RawInput::default());
    gui_click_text(&mut a, "Replace current workflow");
    let t0 = Instant::now();
    while a.nys.running {
        gui_frame(&mut a, egui::RawInput::default());
        assert!(
            t0.elapsed() < Duration::from_secs(120),
            "script run timed out"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    wait_idle(&mut a, 60);
    gui_frame(&mut a, egui::RawInput::default());
    assert!(
        a.error.is_none(),
        "unexpected error after script run: {:?}",
        a.error
    );
    let out_text = a
        .nys
        .output
        .as_ref()
        .expect("script output present")
        .as_ref()
        .expect("script run succeeded");
    assert!(
        out_text.contains("15 engine commands"),
        "expected 15 engine commands in output: {out_text}"
    );

    // Assert all 4 modes (2.671750, 2.333823, 1.631230, 1.611151) and result freshness
    assert_eq!(a.results.len(), 1);
    assert_eq!(
        a.stale_reason(0),
        None,
        "script result must be current in self.engine"
    );
    let sols = &a.results[0].sols;
    assert_eq!(sols.len(), 4);
    let expected_modes = [2.671750, 2.333823, 1.631230, 1.611151];
    for (i, want) in expected_modes.iter().enumerate() {
        let got = sols[i].neff.expect("mode neff").0;
        assert!(
            (got - want).abs() < 1e-5,
            "mode {} neff: got {got:.6}, expected {want:.6}",
            i + 1
        );
    }

    // Assert run is recorded in w.runs with params["w"] == 5e-7 and params["h_si"] == 3e-7
    let w = &a.shell.open[&wid];
    assert_eq!(w.runs.len(), 1, "expected 1 recorded run in w.runs");
    assert_eq!(w.runs[0].params.get("w").copied(), Some(5e-7));
    assert_eq!(w.runs[0].params.get("h_si").copied(), Some(3e-7));
    assert!(!w.runs[0].params.contains_key("parameter_w"));

    // Assert fmt::key_label and fmt::value never render w as Watts ("500 nW" / "Parameter [W]")
    assert_eq!(crate::fmt::key_label("w"), "W");
    assert_eq!(crate::fmt::value("w", 5e-7), "500 nm");
    assert_ne!(crate::fmt::key_label("parameter_w"), "Parameter [W]");
    assert_eq!(crate::fmt::value("parameter_w", 5e-7), "500 nm");

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn open_path_opens_nys_and_nyx_files_without_running_scripts() {
    let dir = std::env::temp_dir().join(format!("nyx-open-ext-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let nys_path = dir.join("demo.nys");
    std::fs::write(&nys_path, "\u{feff}nyx.project_info()\n").unwrap();
    let nyx_path = dir.join("demo.nyx");
    std::fs::write(&nyx_path, b"not-a-zip").unwrap();

    let mut a = app();
    wait_idle(&mut a, 30);

    a.open_path(nys_path.clone());
    assert!(a.nys.open, "opening .nys should open ScriptSheet");
    assert!(
        !a.nys.running,
        "opening .nys must NEVER auto-execute the script"
    );
    assert_eq!(a.nys.path.as_deref(), Some(nys_path.as_path()));
    assert_eq!(a.nys.code, "nyx.project_info()\n");
    assert!(a.error.is_none(), "{:?}", a.error);

    a.open_path(nyx_path.clone());
    assert!(
        !a.nys.open,
        "opening .nyx should close ScriptSheet / show Open sheet"
    );
    assert_eq!(a.shell.sheet, crate::shell::Sheet::Open);
    assert!(a
        .shell
        .open_file
        .as_ref()
        .is_some_and(|(p, _)| p == &nyx_path));

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn single_frame_pointer_clicks_surface_repaints_and_zoom_shortcuts_work() {
    let root = std::env::temp_dir().join(format!("nyx-pointer-repaint-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());

    // Helper running full production `draw_ui` path and returning rendered text rects + repaint status.
    let run_full_frame =
        |app: &mut App, mut raw: egui::RawInput| -> (Vec<(String, egui::Rect)>, bool) {
            raw.screen_rect = Some(egui::Rect::from_min_size(egui::Pos2::ZERO, E2E_SCREEN));
            app.poll();
            app.run_queued();
            if app.rules_dirty {
                app.sync_rules();
            }
            let ctx = app.ctx.clone();
            app.logic_tick(&ctx);
            let mut out = ctx.run_ui(raw, |ui| {
                app.draw_ui(ui);
            });
            out.textures_delta.clear();
            let wants_repaint = out
                .viewport_output
                .values()
                .any(|v| v.repaint_delay.is_zero());
            let mut texts = Vec::new();
            for cs in &out.shapes {
                collect_shape_texts(cs.clip_rect, &cs.shape, &mut texts);
            }
            (texts, wants_repaint)
        };

    let single_frame_click =
        |app: &mut App, pos: egui::Pos2| -> (Vec<(String, egui::Rect)>, bool) {
            let mut raw = egui::RawInput::default();
            raw.events.push(egui::Event::PointerMoved(pos));
            raw.events.push(egui::Event::PointerButton {
                pos,
                button: egui::PointerButton::Primary,
                pressed: true,
                modifiers: egui::Modifiers::NONE,
            });
            raw.events.push(egui::Event::PointerButton {
                pos,
                button: egui::PointerButton::Primary,
                pressed: false,
                modifiers: egui::Modifiers::NONE,
            });
            run_full_frame(app, raw)
        };

    // clear_color must be completely opaque in both light and dark looks
    use eframe::App as _;
    assert_eq!(a.clear_color(&egui::Visuals::light())[3], 1.0);
    assert_eq!(a.clear_color(&egui::Visuals::dark())[3], 1.0);

    // Initial Dashboard frame
    let (texts, _) = run_full_frame(&mut a, egui::RawInput::default());
    let new_wf_btn =
        gui_find_text(&texts, "New workflow").expect("New workflow button on Dashboard");
    let (_, click_repainted) = single_frame_click(&mut a, new_wf_btn.center());
    assert!(click_repainted, "PointerButton frame must request repaint");
    assert_eq!(
        a.shell.sheet,
        crate::shell::Sheet::New,
        "single-frame click on `+ New workflow` failed"
    );
    a.shell.sheet = crate::shell::Sheet::None;

    // Top-bar Settings click in one frame
    let (texts, _) = run_full_frame(&mut a, egui::RawInput::default());
    let settings_btn = gui_find_text(&texts, "Settings").expect("Settings button in top_bar");
    let _ = single_frame_click(&mut a, settings_btn.center());
    assert_eq!(
        a.shell.page,
        crate::shell::Page::Settings,
        "single-frame click on `Settings` failed"
    );

    // Top-bar `+` click in one frame
    let (texts, _) = run_full_frame(&mut a, egui::RawInput::default());
    let plus_btn = gui_find_text(&texts, "+").expect("`+` button in top_bar");
    let _ = single_frame_click(&mut a, plus_btn.center());
    assert_eq!(
        a.shell.sheet,
        crate::shell::Sheet::New,
        "single-frame click on `+` failed"
    );
    a.shell.sheet = crate::shell::Sheet::None;

    // Open a draft workflow and verify single-frame clicks on `Script` and `Compute F5`
    a.new_draft(
        "Click Check",
        crate::shell::Start::Blank {
            physics: "dfs".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);
    let (texts, _) = run_full_frame(&mut a, egui::RawInput::default());
    let script_btn = gui_find_text(&texts, "Script").expect("Script button in wf_bar");
    let _ = single_frame_click(&mut a, script_btn.center());
    assert!(a.nys.open, "single-frame click on `Script` failed");
    a.nys.open = false;

    let (texts, _) = run_full_frame(&mut a, egui::RawInput::default());
    let compute_btn = gui_find_text(&texts, "Compute").expect("Compute F5 button in wf_bar");
    let _ = single_frame_click(&mut a, compute_btn.center());
    assert!(
        a.busy.is_some() || a.shell.run.is_some() || !a.results.is_empty(),
        "single-frame click on `Compute F5` did not trigger solve"
    );
    wait_idle(&mut a, 30);

    // Native hosts skip the WSLg swapchain repaint burst; WSLg triggers a multi-frame burst on resize.
    let was_wslg = a.is_wslg;
    a.is_wslg = false;
    let mut raw_resize = egui::RawInput::default();
    raw_resize
        .viewports
        .get_mut(&egui::ViewportId::ROOT)
        .unwrap()
        .inner_rect = Some(egui::Rect::from_min_size(
        egui::Pos2::ZERO,
        egui::vec2(1280.0, 720.0),
    ));
    let _ = run_full_frame(&mut a, raw_resize);
    assert_eq!(a.repaint_burst, 0);

    a.is_wslg = true;
    let mut raw_max = egui::RawInput::default();
    raw_max
        .viewports
        .get_mut(&egui::ViewportId::ROOT)
        .unwrap()
        .inner_rect = Some(egui::Rect::from_min_size(
        egui::Pos2::ZERO,
        egui::vec2(1920.0, 1080.0),
    ));
    let (_, rep1) = run_full_frame(&mut a, raw_max);
    assert!(rep1 && a.repaint_burst > 0);
    for _ in 0..3 {
        let _ = run_full_frame(&mut a, egui::RawInput::default());
    }
    a.is_wslg = was_wslg;

    // Ctrl+= shortcut zooms and saves to workspace.json cleanly
    let mut raw_zoom = egui::RawInput::default();
    raw_zoom.events.push(egui::Event::Key {
        key: egui::Key::Equals,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::COMMAND,
    });
    let _ = run_full_frame(&mut a, raw_zoom);
    let _ = run_full_frame(&mut a, egui::RawInput::default());
    assert!(
        nyx_engine::facade::store::Workspace::open(&root)
            .unwrap()
            .settings
            .zoom
            > 1.05,
        "Ctrl+= did not persist updated zoom"
    );

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn study_tab_runs_three_grid_convergence_and_results_tab_surfaces_diagnostics_unconditionally() {
    use nyx_engine::facade::physics::{
        DiagnosticSeverity, DiagnosticWarning, NumericalErrorBudget, SolverDiagnostics,
        SpatialErrorEstimate,
    };
    let mut a = app();
    a.load_example(example("02_cantilever"));
    wait_idle(&mut a, 30);

    // Configure new Study convergence controls (grids=3, match=nearest, extrapolate, quantities).
    a.conv_grids = 3;
    a.conv_tol = 0.5;
    a.conv_factor = 0.6;
    a.conv_quantities = "scalar *, value*".into();
    a.compute();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);

    // Inject diagnostics & error_budget on the displayed ResultView to verify unconditional summary rendering while logs stay collapsed.
    if let Some(rv) = a.results.first_mut() {
        let mut r = (*rv.result).clone();
        r.diagnostics = Some(SolverDiagnostics {
            solver_kind: "lu_direct".into(),
            converged: true,
            max_algebraic_residual: 1.25e-13,
            warnings: vec![DiagnosticWarning {
                code: "test_gui_warning".into(),
                severity: DiagnosticSeverity::Warning,
                message: "surface diagnostic summary without opening raw logs".into(),
            }],
            ..Default::default()
        });
        r.error_budget = Some(NumericalErrorBudget {
            algebraic_rel: 1.25e-13,
            spatial_discretization: Some(SpatialErrorEstimate {
                method: "roache_gci_3grid".into(),
                rel_bound: 4.5e-4,
                is_epistemic_bound: false,
                observed_order: Some(2.0),
                refinement_ratio: Some(1.66),
                safety_factor: Some(1.25),
                extrapolated_scalars_only: Some(true),
            }),
            combined_num_uncertainty_rel: Some(4.5e-4),
            ..Default::default()
        });
        rv.result = Arc::new(r);
    }

    a.check_convergence();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    let c = a
        .convergence
        .as_ref()
        .expect("3-grid convergence answer stored");
    assert_eq!(c["grids"], json!(3), "{c}");
    assert!(c.get("gci").is_some(), "expected 3-grid GCI payload: {c}");

    // Render Study and Results tabs without opening the collapsed solver log.
    let ctx = a.ctx.clone();
    a.tab = Tab::Study;
    frame(&ctx, |ui| a.inspector(ui));

    a.tab = Tab::Results;
    a.show_results = true;
    frame(&ctx, |ui| a.inspector(ui));
}

#[test]
fn convergence_check_does_not_mark_displayed_result_stale() {
    let mut a = app();
    a.load_example(example("02_cantilever"));
    wait_idle(&mut a, 30);

    a.compute();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    assert_eq!(a.stale_reason(0), None);

    a.conv_grids = 2;
    a.conv_tol = 0.5;
    a.conv_factor = 0.7;
    a.check_convergence();
    wait_idle(&mut a, 120);
    assert!(a.error.is_none(), "{:?}", a.error);
    assert!(
        a.convergence.is_some(),
        "convergence payload should be populated"
    );
    assert_eq!(
        a.stale_reason(0),
        None,
        "displayed result must remain current after convergence check attaches Check"
    );

    a.new_project("dfs", false, "Electrostatics, 2D");
    wait_idle(&mut a, 30);
    assert!(
        a.convergence.is_none(),
        "switching to a new project must clear prior convergence result"
    );
}

#[test]
fn failed_workflow_load_clears_stale_model_and_disables_compute() {
    let root = std::env::temp_dir().join(format!("nyx-f3-load-err-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());

    a.new_draft(
        "Good WF",
        crate::shell::Start::Blank {
            physics: "dfs".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);
    let good_id = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected workflow page, got {other:?}"),
    };
    assert!(a.ensure_dir(&good_id));
    a.flush();

    a.new_draft(
        "Broken WF",
        crate::shell::Start::Blank {
            physics: "ems".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);
    let bad_id = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected workflow page, got {other:?}"),
    };
    assert!(a.ensure_dir(&bad_id));
    a.flush();

    let bad_spec = a.shell.open[&bad_id].dir.as_ref().unwrap().spec_path("e1");
    std::fs::write(&bad_spec, "{ not valid json").unwrap();

    a.show_workflow(&good_id);
    wait_idle(&mut a, 30);
    assert!(a.doc.mesh.is_some());

    a.show_workflow(&bad_id);
    wait_idle(&mut a, 30);
    assert!(
        a.active_load_error().is_some(),
        "broken workflow must record load_error"
    );
    assert!(
        a.error.is_some(),
        "broken workflow must set shell error banner"
    );
    assert!(
        a.doc.mesh.is_none(),
        "stale mesh from previous workflow must be cleared"
    );
    assert!(a.results.is_empty(), "stale results must be cleared");
    assert!(
        a.shell.loaded.is_none(),
        "broken workflow must not pretend to be loaded"
    );
    assert!(
        !a.ensure_dir(&bad_id),
        "ensure_dir must refuse when load_error is present"
    );

    a.shell_compute();
    assert!(
        a.busy.is_none(),
        "shell_compute must refuse to run on broken workflow"
    );

    let texts = gui_frame(&mut a, egui::RawInput::default());
    assert!(
        texts
            .iter()
            .any(|(t, _)| t.contains("Could not open this workflow")),
        "failed load card must render in CentralPanel"
    );
    assert!(
        texts.iter().any(|(t, _)| t == "Dismiss"),
        "dismissible error banner must render in shell mode"
    );

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn invalid_mesh_edit_sets_mesh_error_and_clears_results() {
    let mut a = app();
    a.load_example(example("02_cantilever"));
    wait_idle(&mut a, 30);
    a.compute();
    wait_idle(&mut a, 120);
    assert!(!a.results.is_empty());

    a.mesh_edit.h = -1.0;
    a.rebuild_mesh();
    assert!(
        a.doc.mesh_error.is_some(),
        "invalid mesh settings must set doc.mesh_error"
    );
    assert!(
        a.results.is_empty(),
        "stale results must be cleared on mesh failure"
    );
    assert!(!a.show_results);

    let ctx = a.ctx.clone();
    frame(&ctx, |ui| a.viewport_ui(ui));
}

#[test]
fn study_switch_preserves_params_cache_and_driven_defaults() {
    let mut a = app();
    wait_idle(&mut a, 30);
    a.new_project("ems", false, "Wave optics, 2D");
    wait_idle(&mut a, 30);

    let ctx = a.ctx.clone();
    a.tab = Tab::Study;
    frame(&ctx, |ui| a.inspector(ui));

    // Switch from modes -> driven and verify driven defaults exist
    if let Some(p) = a.engine.registry().get("ems") {
        let driven = p
            .studies()
            .into_iter()
            .find(|s| s.kind == "driven")
            .expect("ems has driven study");
        let mut spec = a.engine.project().spec("ems").unwrap().clone();
        a.study_params_cache.insert(
            ("ems".into(), spec.study.kind.clone()),
            spec.study.params.clone(),
        );
        spec.study.kind = "driven".into();
        spec.study.params = Value::Null;
        crate::forms::fill_study_defaults(&driven.kind, &driven.params, &mut spec.study.params);
        assert!(
            spec.study.params.get("f_min").is_some() && spec.study.params.get("f_max").is_some(),
            "driven study must populate frequency sweep defaults: {}",
            spec.study.params
        );
        spec.study.params["f_min"] = json!(1.8e14);
        a.study_params_cache
            .insert(("ems".into(), "driven".into()), spec.study.params.clone());

        let restored = a
            .study_params_cache
            .get(&("ems".into(), "driven".into()))
            .cloned()
            .unwrap();
        assert_eq!(restored["f_min"], json!(1.8e14));
    }
}

#[test]
fn per_workflow_nys_drawer_state_and_worker_flags() {
    let root = std::env::temp_dir().join(format!("nyx-nys-per-wf-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());

    a.new_draft(
        "WF One",
        crate::shell::Start::Blank {
            physics: "dfs".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);
    let wf1 = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected workflow page, got {other:?}"),
    };
    a.open_nys_script();
    a.nys.code = "nyx.project_info()\n".into();
    assert!(a.nys.open);

    a.new_draft(
        "WF Two",
        crate::shell::Start::Blank {
            physics: "ems".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);
    let wf2 = match &a.shell.page {
        crate::shell::Page::Workflow(id) => id.clone(),
        other => panic!("expected workflow page, got {other:?}"),
    };
    assert_ne!(wf1, wf2);
    assert!(
        !a.nys.open,
        "switching to wf2 should have its own closed script drawer"
    );

    // Switch to Dashboard: drawer must stay hidden and Ctrl+Shift+R must not open it on Dashboard
    a.flush();
    a.shell.page = crate::shell::Page::Dashboard;
    a.sync_nys_on_page_change(None);
    a.toggle_nys_script();
    assert!(!a.nys.open, "Script drawer must not open on Dashboard");

    // Switch back to WF One: drawer and code restore
    a.show_workflow(&wf1);
    wait_idle(&mut a, 30);
    assert!(a.nys.open, "wf1 drawer open state must restore");
    assert_eq!(a.nys.code, "nyx.project_info()\n");

    assert!(!a.cancel_requested());
    assert!(!a.child_workers);

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn e2e_gui_calm_v05_rail_overview_tuck_subcard_guardrails_and_light_theme() {
    let root = std::env::temp_dir().join(format!("nyx-calm-v05-e2e-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());
    a.new_draft(
        "Calm v0.5",
        crate::shell::Start::Blank {
            physics: "ems".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);

    // Warm up two frames for egui layout sizing
    gui_frame(&mut a, Default::default());
    let texts = gui_frame(&mut a, Default::default());
    assert!(
        gui_find_text(&texts, "Overview").is_some(),
        "left rail must render Overview"
    );

    // 1. Overview Stage Bay cartridge toggle (via rail + Esc)
    gui_click_text(&mut a, "Overview");
    let texts = gui_frame(&mut a, Default::default());
    assert_eq!(
        a.active_picker().open,
        Some(crate::picker::PickerKind::Overview),
        "clicking Overview must open Stage Bay Overview cartridge"
    );
    assert!(
        a.shell.current_mut().unwrap().overview_open,
        "clicking Overview must sync overview_open"
    );
    assert!(
        gui_find_text(&texts, "Model Overview").is_some(),
        "Overview cartridge title missing"
    );
    assert!(
        gui_find_text(&texts, "DECISION LEDGER").is_some(),
        "Decision Ledger header missing"
    );

    gui_send_key(&mut a, egui::Key::Escape, egui::Modifiers::NONE);
    let _ = gui_frame(&mut a, Default::default());
    assert_eq!(
        a.active_picker().open,
        None,
        "Esc must close Overview Stage Bay cartridge"
    );
    assert!(
        !a.shell.current_mut().unwrap().overview_open,
        "Esc must sync overview_open = false"
    );

    // 2. Study stage -> Stage Bay Sweep cartridge -> 2B drawer tuck -> expand -> Esc dismissal
    gui_click_text(&mut a, "Study");
    let texts = gui_frame(&mut a, Default::default());
    assert_eq!(a.tab, Tab::Study);
    assert!(
        gui_find_text(&texts, "Sweep").is_some(),
        "Study header must expose Sweep trigger"
    );

    gui_click_text(&mut a, "Sweep");
    let texts = gui_frame(&mut a, Default::default());
    assert_eq!(
        a.active_picker().open,
        Some(crate::picker::PickerKind::Sweep)
    );
    assert!(
        gui_find_text(&texts, "Parameter Sweep").is_some(),
        "Sweep Stage Bay cartridge must render"
    );

    let tuck_rect = crate::commands::prev_rect(&a.ctx, crate::commands::CMD_TUCK.id)
        .expect("vector Tuck button rect must be registered");
    gui_click_at(&mut a, tuck_rect.center());
    let texts = gui_frame(&mut a, Default::default());
    assert!(
        a.shell.current_mut().unwrap().drawer_tucked,
        "clicking Tuck icon must tuck primary drawer"
    );
    assert!(
        gui_find_text(&texts, "Parameter Sweep").is_some(),
        "Sweep Stage Bay must stay open while drawer is tucked"
    );
    assert!(
        crate::commands::prev_rect(&a.ctx, crate::commands::CMD_EXPAND.id).is_some(),
        "tucked edge tab must register vector Expand button rect"
    );

    let exp_rect = crate::commands::prev_rect(&a.ctx, crate::commands::CMD_EXPAND.id)
        .expect("vector Expand button rect");
    gui_click_at(&mut a, exp_rect.center());
    let _ = gui_frame(&mut a, Default::default());
    assert!(
        !a.shell.current_mut().unwrap().drawer_tucked,
        "clicking Expand icon must expand primary drawer"
    );

    gui_send_key(&mut a, egui::Key::Escape, egui::Modifiers::NONE);
    let _ = gui_frame(&mut a, Default::default());
    assert_eq!(
        a.active_picker().open,
        None,
        "Esc must dismiss active Stage Bay cartridge"
    );

    // 3. INC-03 guardrail surfaces in Study and applies one-click fix
    if let Some(mut spec) = a.engine.project().spec("ems").cloned() {
        spec.order = 2;
        a.set_problem("ems", &spec);
    }
    a.mesh_edit.singular_edges = Some("quarter_point".into());
    let texts = gui_frame(&mut a, Default::default());
    assert!(
        gui_find_text(&texts, "INC-03").is_some(),
        "INC-03 guardrail must surface on Study"
    );
    assert!(
        gui_find_text(&texts, "Set singular_edges = none").is_some(),
        "INC-03 one-click fix button missing"
    );

    gui_click_text(&mut a, "Set singular_edges = none");
    let _ = gui_frame(&mut a, Default::default());
    assert_eq!(
        a.mesh_edit.singular_edges.as_deref(),
        Some("none"),
        "one-click fix must set singular_edges = none"
    );

    // 4. Exception-only Viewport HUD: View ▾ menu -> Deviation Chip -> Fit View
    gui_click_text(&mut a, "View ▾");
    let _ = gui_frame(&mut a, Default::default());
    gui_click_text(&mut a, "Mesh Edges");
    let texts = gui_frame(&mut a, Default::default());
    assert!(
        a.show_edges,
        "selecting Mesh Edges from View menu must enable mesh edges"
    );
    assert!(
        gui_find_text(&texts, "Mesh Edges ×").is_some(),
        "active mesh overlay must appear as Exception-Only Deviation Chip"
    );

    gui_click_text(&mut a, "Mesh Edges ×");
    let _ = gui_frame(&mut a, Default::default());
    assert!(
        !a.show_edges,
        "clicking Mesh Edges × deviation chip must restore default Regions view"
    );

    let labels_before = a.show_numbers;
    gui_click_text(&mut a, "View ▾");
    let _ = gui_frame(&mut a, Default::default());
    gui_click_text(&mut a, "Labels (regions & boundaries)");
    let _ = gui_frame(&mut a, Default::default());
    assert_eq!(
        a.show_numbers, !labels_before,
        "toggling Labels in View menu must flip show_numbers"
    );

    let fit_before = a.vp.fit_token;
    gui_click_text(&mut a, "Fit View");
    let _ = gui_frame(&mut a, Default::default());
    assert!(
        a.vp.fit_token > fit_before,
        "clicking Fit View must increment fit_token"
    );

    // 5. F08 Light Editorial <-> Dark toggle preserving dark instrument stage
    let dark0 = crate::theme::is_dark(&a.ctx);
    let first_lbl = if dark0 { "Light" } else { "Dark" };
    let second_lbl = if dark0 { "Dark" } else { "Light" };
    gui_click_text(&mut a, first_lbl);
    let _ = gui_frame(&mut a, Default::default());
    assert_eq!(
        crate::theme::is_dark(&a.ctx),
        !dark0,
        "clicking {first_lbl} on rail must toggle theme"
    );
    gui_click_text(&mut a, second_lbl);
    let _ = gui_frame(&mut a, Default::default());
    assert_eq!(
        crate::theme::is_dark(&a.ctx),
        dark0,
        "clicking {second_lbl} on rail must restore theme"
    );
    if crate::theme::is_dark(&a.ctx) {
        gui_click_text(&mut a, "Light");
        let _ = gui_frame(&mut a, Default::default());
    }
    assert!(
        !crate::theme::is_dark(&a.ctx),
        "F08 Light Editorial mode must have light chrome"
    );
    assert_eq!(
        crate::theme::canvas_mode(&a.ctx, a.shell.settings().canvas == "theme"),
        crate::tokens::Mode::Dark,
        "F08 Light Editorial chrome must preserve dark instrument stage"
    );

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn e2e_gui_ergonomics_shortcuts_and_calm_affordances() {
    let root = std::env::temp_dir().join(format!("nyx-ergo-e2e-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());
    a.new_draft(
        "Ergonomics",
        crate::shell::Start::Blank {
            physics: "ems".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);

    gui_frame(&mut a, Default::default());
    let texts = gui_frame(&mut a, Default::default());
    assert!(
        gui_find_text(&texts, "View ▾").is_some(),
        "HUD must include View ▾ dropdown"
    );

    // Alt+5 -> Results (bugfix from previous Alt+5/6 swap), Alt+6 -> Sweep, Alt+7 -> Runs
    gui_send_key(&mut a, egui::Key::Num5, egui::Modifiers::ALT);
    assert_eq!(a.tab, Tab::Results, "Alt+5 must open Results tab");

    gui_send_key(&mut a, egui::Key::Num6, egui::Modifiers::ALT);
    assert_eq!(a.tab, Tab::Study, "Alt+6 must open Study tab");
    assert!(
        a.shell.current_mut().unwrap().sweep.shown,
        "Alt+6 must expand Sweep"
    );

    gui_send_key(&mut a, egui::Key::Num7, egui::Modifiers::ALT);
    assert_eq!(
        a.shell.current_mut().unwrap().sub,
        crate::shell::Sub::Runs,
        "Alt+7 must open Runs view"
    );

    // Alt+O toggles Overview, Ctrl+B toggles drawer tuck, Alt+S toggles Split, Ctrl+Shift+L toggles Theme
    gui_send_key(&mut a, egui::Key::O, egui::Modifiers::ALT);
    assert!(
        a.shell.current_mut().unwrap().overview_open,
        "Alt+O must open Overview"
    );
    gui_send_key(&mut a, egui::Key::O, egui::Modifiers::ALT);
    assert!(
        !a.shell.current_mut().unwrap().overview_open,
        "Alt+O must close Overview"
    );

    gui_send_key(&mut a, egui::Key::B, egui::Modifiers::COMMAND);
    assert!(
        a.shell.current_mut().unwrap().drawer_tucked,
        "Ctrl+B must tuck drawer"
    );
    gui_send_key(&mut a, egui::Key::B, egui::Modifiers::COMMAND);
    assert!(
        !a.shell.current_mut().unwrap().drawer_tucked,
        "Ctrl+B must expand drawer"
    );

    gui_send_key(&mut a, egui::Key::S, egui::Modifiers::ALT);
    assert!(
        a.shell.current_mut().unwrap().split_results,
        "Alt+S must toggle Split"
    );
    gui_send_key(&mut a, egui::Key::S, egui::Modifiers::ALT);
    assert!(
        !a.shell.current_mut().unwrap().split_results,
        "Alt+S must untoggle Split"
    );

    let dark0 = crate::theme::is_dark(&a.ctx);
    gui_send_key(
        &mut a,
        egui::Key::L,
        egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
    );
    assert_eq!(
        crate::theme::is_dark(&a.ctx),
        !dark0,
        "Ctrl+Shift+L must toggle theme"
    );
    gui_send_key(
        &mut a,
        egui::Key::L,
        egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
    );
    assert_eq!(
        crate::theme::is_dark(&a.ctx),
        dark0,
        "Ctrl+Shift+L must restore theme"
    );

    // Feature duplication creates unique ID & _copy name and skips Overlay
    let before_len = a.geom_edit.features.len();
    let src_name = a.geom_edit.features[0].name.clone();
    let new_id = crate::geomui::duplicate_feature(&mut a.geom_edit, 0)
        .expect("first feature should duplicate");
    assert_eq!(a.geom_edit.features.len(), before_len + 1);
    assert_eq!(a.geom_edit.features[1].id, new_id);
    assert_eq!(a.geom_edit.features[1].name, format!("{src_name}_copy"));
    if let Some(ov_idx) = a
        .geom_edit
        .features
        .iter()
        .position(|f| matches!(f.op, nyx_engine::facade::geom::model::Op::Overlay { .. }))
    {
        assert!(crate::geomui::duplicate_feature(&mut a.geom_edit, ov_idx).is_none());
    }

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn third_sidebar_picker_esc_priority_inline_materials_and_hud_slice() {
    let root = std::env::temp_dir().join(format!("nyx-e2e-picker-hud-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).unwrap();

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());
    assert!(a.shell.active());

    // Create a blank 2D EM waves workflow -> spawns Nyxling 2D automatically
    gui_click_text(&mut a, "+");
    gui_click_text(&mut a, "Blank experiment");
    gui_click_text(&mut a, "EM waves");
    gui_click_text(&mut a, "2D section");
    gui_click_text(&mut a, "Create workflow");
    wait_idle(&mut a, 30);

    // Toggle Overview open in Stage Bay (Alt+O), scroll to "+ add feature", push AddFeature onto the cartridge stack, and press Esc:
    // First Esc must pop AddFeature and restore Overview without closing Stage Bay!
    gui_send_key(&mut a, egui::Key::O, egui::Modifiers::ALT);
    assert_eq!(
        a.active_picker().open,
        Some(crate::picker::PickerKind::Overview)
    );
    assert!(a.shell.current_mut().unwrap().overview_open);
    for _ in 0..8 {
        let t = gui_frame(&mut a, egui::RawInput::default());
        if t.iter()
            .any(|(s, r)| s == "+ add feature" && r.max.x < 700.0 && r.max.y <= E2E_SCREEN.y - 20.0)
        {
            break;
        }
        gui_scroll_inspector(&mut a, -220.0);
    }
    gui_click_text(&mut a, "+ add feature");
    assert_eq!(
        a.active_picker().open,
        Some(crate::picker::PickerKind::AddFeature)
    );

    gui_send_key(&mut a, egui::Key::Escape, egui::Modifiers::NONE);
    assert_eq!(
        a.active_picker().open,
        Some(crate::picker::PickerKind::Overview),
        "Esc must pop AddFeature and restore stacked Overview cartridge"
    );
    assert!(
        a.shell.current_mut().unwrap().overview_open,
        "Esc popping top cartridge must keep Overview active"
    );
    // Close Overview for clean canvas and scroll back up to clad_box's inline "silica" pill
    gui_send_key(&mut a, egui::Key::O, egui::Modifiers::ALT);
    assert!(!a.active_picker().is_open());
    for _ in 0..8 {
        let t = gui_frame(&mut a, egui::RawInput::default());
        if t.iter()
            .any(|(s, r)| s == "silica" && r.max.x < 700.0 && r.min.y >= 245.0)
        {
            break;
        }
        gui_scroll_inspector(&mut a, 220.0);
    }

    // Click inline material pill ("silica") on the clad feature -> opens third sidebar Material picker
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let silica_pill = texts
        .iter()
        .filter(|(t, r)| t == "silica" && r.max.x < 700.0)
        .map(|(_, r)| *r)
        .next()
        .expect("inline material pill 'silica' in Geometry inspector");
    gui_click_at(&mut a, silica_pill.center());
    assert!(matches!(
        a.active_picker().open,
        Some(crate::picker::PickerKind::Material { target_region: Some(ref r), .. }) if r == "clad"
    ));

    // Type "silicon" into the auto-focused search box, pick it -> auto-collapses unpinned sidebar & updates "clad"
    let mut search_in = egui::RawInput::default();
    search_in.events.push(egui::Event::Text("silicon".into()));
    let ptexts = gui_frame(&mut a, search_in);
    let si_stem = ptexts
        .iter()
        .rev()
        .find(|(t, r)| t == "silicon" && r.max.x < 900.0)
        .map(|(_, r)| *r)
        .expect("'silicon' row inside third sidebar Material picker");
    gui_click_at(&mut a, si_stem.center());
    assert!(
        !a.active_picker().is_open(),
        "unpinned Material picker must auto-collapse after pick"
    );
    assert_eq!(
        a.engine
            .project()
            .spec("ems")
            .unwrap()
            .materials
            .get("clad"),
        Some(&nyx_engine::facade::physics::MaterialAssign::Named(
            "silicon".into()
        ))
    );

    // Switch to a 3D solid blank critter (Nyxling3D) via top_bar '+' -> New workflow sheet and click "Slice" -> "Z" in 3D HUD
    let texts = gui_frame(&mut a, egui::RawInput::default());
    let top_plus = texts
        .iter()
        .filter(|(t, _)| t == "+")
        .map(|(_, r)| *r)
        .min_by(|x, y| x.min.y.partial_cmp(&y.min.y).unwrap())
        .expect("top_bar '+' button");
    gui_click_at(&mut a, top_plus.center());
    gui_click_text(&mut a, "Blank experiment");
    gui_click_text(&mut a, "EM waves");
    gui_click_text(&mut a, "3D solid (CAD-style)");
    gui_click_text(&mut a, "Create workflow");
    wait_idle(&mut a, 30);
    assert_eq!(a.doc.dim(), 3);
    assert!(a
        .doc
        .mesh
        .as_ref()
        .is_some_and(|m| m.n_cells() > 0 && m.n_cells() < 15_000));

    gui_click_text(&mut a, "View ▾");
    let _ = gui_frame(&mut a, Default::default());
    gui_click_text(&mut a, "Slice View (3D clip plane)");
    assert!(
        a.slice_hud_open,
        "Slice View in View menu must toggle slice popover open"
    );
    gui_click_text(&mut a, "Z");
    assert_eq!(
        a.mesh_clip_axis,
        Some(2),
        "Z button in Slice HUD must set Z clip axis"
    );
    assert_eq!(a.vp.clip_axis, Some(2));

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn preview_run_point_switches_to_preview_origin_and_returns_to_live() {
    use nyx_engine::facade::physics::{Field, Solution, SolveResult};
    use nyx_engine::facade::{MixedDiscretisation, SimplexMesh};
    use std::collections::BTreeMap;

    let mut a = app();
    let mesh = Arc::new(
        MixedDiscretisation::from_simplex_mesh(&SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            vec![0, 1, 2],
            vec![1],
            vec![0, 1, 1, 2, 2, 0],
            vec![1, 1, 1],
        ))
        .unwrap(),
    );
    let live_res = Arc::new(SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 1,
        dim: 2,
        dofs: 3,
        seconds: 0.05,
        solutions: vec![Solution {
            label: "live m1".into(),
            fields: vec![Field::scalar("|E|", "V/m", vec![1.0, 1.0, 1.0])],
            ..Default::default()
        }],
        ..Default::default()
    });
    a.doc.set_preview_mesh(mesh.clone(), None);
    a.results.push(crate::state::ResultView::new(
        "Modes".into(),
        Some("ems".into()),
        live_res,
        &mesh,
    ));
    a.current = Some(0);

    let prev_res = Arc::new(SolveResult {
        physics: "ems".into(),
        study: "modes".into(),
        order: 1,
        dim: 2,
        dofs: 3,
        seconds: 0.03,
        solutions: vec![
            Solution {
                label: "prev m1".into(),
                fields: vec![Field::scalar("|E|", "V/m", vec![2.0, 2.0, 2.0])],
                ..Default::default()
            },
            Solution {
                label: "prev m2".into(),
                fields: vec![Field::scalar("|E|", "V/m", vec![3.0, 3.0, 3.0])],
                ..Default::default()
            },
        ],
        ..Default::default()
    });
    a.enter_preview_result(
        "w = 450 nm".into(),
        Some("run-42".into()),
        mesh,
        None,
        BTreeMap::from([("ems".into(), prev_res)]),
        1,
    );
    assert!(a.is_previewing());
    assert_eq!(a.results[0].sol, 1);
    assert_eq!(a.results[0].sols[1].label, "prev m2");

    a.return_to_live_results();
    assert!(!a.is_previewing());
    assert_eq!(a.results[0].sols[0].label, "live m1");
}

#[test]
fn idle_frames_avoid_csg_eval_and_undo_spec_serialization() {
    let root = std::env::temp_dir().join(format!("nyx-idle-perf-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());
    let ex_path = examples::list()[example("15_soi_wire")].path.clone();
    a.new_draft("IdlePerf", crate::shell::Start::Example(ex_path));
    wait_idle(&mut a, 30);

    // Warm up Materials tab + idle snapshot so caches are primed.
    gui_click_text(&mut a, "Materials");
    let _ = gui_frame(&mut a, Default::default());
    let _ = gui_frame(&mut a, Default::default());
    let _ = a.all_domain_entries();
    let _ = a.material_regions();
    let ctx = a.ctx.clone();
    a.record_undo_snapshot(&ctx);

    // Clean idle frames must perform zero CSG evaluations and zero undo JSON serializations.
    a.geom_eval_count.set(0);
    a.undo_spec_json_count.set(0);
    for _ in 0..5 {
        let _ = gui_frame(&mut a, Default::default());
        assert!(!a.all_domain_entries().is_empty());
        assert!(!a.material_regions().is_empty());
        a.record_undo_snapshot(&ctx);
    }
    assert_eq!(
        a.geom_eval_count.get(),
        0,
        "clean idle frames must not re-run geomdrive::evaluate"
    );
    assert_eq!(
        a.undo_spec_json_count.get(),
        0,
        "clean idle frames must not serialize spec_json for undo"
    );

    // An actual edit via set_problem must invalidate the undo snapshot gate.
    let spec = a.engine.project().spec("ems").unwrap().clone();
    a.set_problem("ems", &spec);
    a.record_undo_snapshot(&ctx);
    assert_eq!(
        a.undo_spec_json_count.get(),
        1,
        "set_problem edit must invalidate the undo snapshot gate"
    );

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn e2e_v08_lifo_esc_slide_over_canvas_floor_and_live_scrub_undo_purity() {
    let root = std::env::temp_dir().join(format!("nyx-v08-e2e-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);

    let mut a = app();
    wait_idle(&mut a, 30);
    a.attach_workspace(root.clone());
    a.new_draft(
        "v0.8 Checks",
        crate::shell::Start::Blank {
            physics: "ems".into(),
            three_d: false,
        },
    );
    wait_idle(&mut a, 30);
    let _ = gui_frame(&mut a, Default::default());
    let _ = gui_frame(&mut a, Default::default());

    // 1. Strict LIFO Esc: Vernier Legend (F1) & inline Row Action Tray dismiss before confirm_cancel
    a.busy = Some(("solve".into(), Instant::now()));
    gui_send_key(&mut a, egui::Key::F1, egui::Modifiers::NONE);
    assert!(
        crate::commands::is_vernier_open(&a.ctx),
        "F1 must open Vernier Legend"
    );
    gui_send_key(&mut a, egui::Key::Escape, egui::Modifiers::NONE);
    assert!(
        !crate::commands::is_vernier_open(&a.ctx),
        "Esc must dismiss Vernier Legend first"
    );
    assert!(
        !a.shell.confirm_cancel,
        "Esc closing Vernier Legend must not trigger solver cancel dialog"
    );

    crate::kit::toggle_row_tray(&a.ctx, "feat_test_row");
    assert!(crate::kit::has_open_row_tray(&a.ctx));
    gui_send_key(&mut a, egui::Key::Escape, egui::Modifiers::NONE);
    assert!(
        !crate::kit::has_open_row_tray(&a.ctx),
        "Esc must dismiss inline Row Action Tray before cancel confirmation"
    );
    assert!(
        !a.shell.confirm_cancel,
        "Esc closing Row Action Tray must not trigger solver cancel dialog"
    );
    a.busy = None;

    // 2. 960x540 narrow viewport (200% zoom) forces Stage Bay slide-over & protects >= 420 px canvas
    gui_send_key(&mut a, egui::Key::O, egui::Modifiers::ALT);
    assert_eq!(
        a.active_picker().open,
        Some(crate::picker::PickerKind::Overview)
    );
    let _ = gui_frame_sized(&mut a, Default::default(), egui::vec2(960.0, 540.0));
    let narrow_texts = gui_frame_sized(&mut a, Default::default(), egui::vec2(960.0, 540.0));
    assert!(crate::picker::should_slide_over(960.0));
    assert!(
        gui_find_text(&narrow_texts, "Back to Geometry").is_some(),
        "960 px viewport with open Stage Bay must render in-place slide-over over Inspector"
    );
    assert!(
        crate::picker::effective_canvas_width(960.0, 64.0, 380.0, true, 320.0)
            >= crate::picker::MIN_VIEWPORT_WIDTH
    );
    gui_send_key(&mut a, egui::Key::Escape, egui::Modifiers::NONE);
    let _ = gui_frame(&mut a, Default::default());

    // 3. Live-scrub in Material cartridge performs zero undo snapshots / problem edits until applied
    let ctx = a.ctx.clone();
    let undo_before = a
        .shell
        .current_mut()
        .map(|w| w.undo.get(&w.exp).map_or(0, Vec::len))
        .unwrap_or(0);
    let spec_before = a.engine.project().spec("ems").cloned();
    a.open_picker(
        &ctx,
        crate::picker::PickerKind::Material {
            target_region: Some("clad".into()),
            physics_id: "ems".into(),
            allow_custom: true,
        },
    );
    let _ = gui_frame(&mut a, Default::default());
    gui_send_key(&mut a, egui::Key::ArrowDown, egui::Modifiers::NONE);
    assert!(
        a.active_picker().live_scrub.is_some(),
        "ArrowDown in Material cartridge must populate live_scrub indicator"
    );
    let undo_after = a
        .shell
        .current_mut()
        .map(|w| w.undo.get(&w.exp).map_or(0, Vec::len))
        .unwrap_or(0);
    assert_eq!(
        undo_after, undo_before,
        "live_scrub navigation must never push undo snapshots"
    );
    assert_eq!(
        a.engine.project().spec("ems").cloned(),
        spec_before,
        "live_scrub navigation must not mutate project spec before Enter/click"
    );

    let _ = std::fs::remove_dir_all(&root);
}
