// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! `nyx check` and `nyx run` (productivity plan S1, ADR 89): the command line checks a list before it runs, names the bad line, exits 2 and runs
//! nothing; a good list is planned without meshing and runs through the engine's commands.

use std::path::PathBuf;
use std::process::{Command, Output};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .unwrap()
}

fn nyx(args: &[&str]) -> Output {
    // run from the repository root, as the lists' relative example paths expect
    Command::new(env!("CARGO_BIN_EXE_nyx"))
        .args(args)
        .current_dir(root())
        .output()
        .expect("the nyx program")
}

fn tmp(name: &str) -> PathBuf {
    let p = std::env::temp_dir().join(format!("nyx-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&p);
    std::fs::create_dir_all(&p).unwrap();
    p
}

fn text(o: &[u8]) -> String {
    String::from_utf8_lossy(o).into_owned()
}

#[test]
fn check_prints_the_plan_of_a_workflow_and_exits_zero() {
    let o = nyx(&["check", "tools/workflows/w1_soi_width.jsonl"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    let out = text(&o.stdout);
    assert!(out.contains("6 mesh build(s) and 6 solve job(s)"), "{out}");
    assert!(out.contains("nothing was meshed, solved or written"));
}

#[test]
fn check_names_a_bad_line_and_exits_two() {
    let dir = tmp("bad");
    let f = dir.join("bad.jsonl");
    std::fs::write(
        &f,
        "{\"cmd\":\"project_open\",\"args\":{\"path\":\"examples/15_soi_wire.nyx.json\"}}\n{\"cmd\":\"set_param\",\"args\":{\"name\":\"w\"}}\n{\"cmd\":\"solve_runn\"}\n",
    )
    .unwrap();
    let o = nyx(&["check", f.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2));
    let err = text(&o.stderr);
    assert!(
        err.contains("line 2, set_param") && err.contains("missing 'value'"),
        "{err}"
    );
    assert!(
        err.contains("line 3, solve_runn") && err.contains("did you mean solve_run"),
        "{err}"
    );
    // `--json` is for an agent: the problems are in the report
    let j = nyx(&["check", f.to_str().unwrap(), "--json"]);
    let v: serde_json::Value = serde_json::from_str(&text(&j.stdout)).expect("a JSON report");
    assert_eq!(v["problems"].as_array().unwrap().len(), 2);
    assert_eq!(v["problems"][0]["line"], 2);
}

#[test]
fn run_refuses_a_bad_list_before_running_anything_and_runs_a_good_one() {
    let dir = tmp("run");
    let ws = dir.join("ws");
    let bad = dir.join("bad.jsonl");
    std::fs::write(
        &bad,
        "{\"cmd\":\"project_open\",\"args\":{\"path\":\"examples/15_soi_wire.nyx.json\"}}\n{\"cmd\":\"solve_run\"}\n{\"cmd\":\"set_param\",\"args\":{\"name\":\"w\"}}\n",
    )
    .unwrap();
    let o = nyx(&[
        "run",
        bad.to_str().unwrap(),
        "--workspace",
        ws.to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(2), "{}", text(&o.stderr));
    assert!(
        !text(&o.stdout).contains("solve_run"),
        "a command ran: {}",
        text(&o.stdout)
    );
    assert!(
        !ws.exists(),
        "a workspace was made for a list that never ran"
    );

    let good = dir.join("good.jsonl");
    std::fs::write(
        &good,
        "{\"cmd\":\"project_open\",\"args\":{\"path\":\"examples/15_soi_wire.nyx.json\"}}\n{\"cmd\":\"solve_run\"}\n{\"cmd\":\"result_info\",\"args\":{\"physics\":\"ems\"}}\n",
    )
    .unwrap();
    let o = nyx(&[
        "run",
        good.to_str().unwrap(),
        "--workspace",
        ws.to_str().unwrap(),
        "--json",
    ]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    let rows: Vec<serde_json::Value> = text(&o.stdout)
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[1]["cmd"], "solve_run");
    assert!(
        rows[1]["reply"]["run"]["id"].is_string(),
        "the solve was not recorded: {}",
        rows[1]
    );
    assert!(ws.exists());
}

#[test]
fn run_exits_one_when_a_command_fails_and_names_it() {
    let dir = tmp("fail");
    let f = dir.join("fail.jsonl");
    // passes the check (the feature name is just text) and fails when the engine runs it? the plan catches it too: skip the check
    std::fs::write(
        &f,
        "{\"cmd\":\"project_open\",\"args\":{\"path\":\"examples/15_soi_wire.nyx.json\"}}\n{\"cmd\":\"remove_feature\",\"args\":{\"name\":\"nothing_like_this\"}}\n{\"cmd\":\"project_info\"}\n",
    )
    .unwrap();
    let o = nyx(&["run", f.to_str().unwrap(), "--no-check"]);
    assert_eq!(o.status.code(), Some(1));
    assert!(
        text(&o.stderr).contains("line 2, remove_feature"),
        "{}",
        text(&o.stderr)
    );
    assert!(
        !text(&o.stdout).contains("project_info"),
        "a command after the failure ran"
    );
    // with the check on, the plan finds the same line and nothing runs
    let o = nyx(&["run", f.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2));
    assert!(text(&o.stderr).contains("line 2, remove_feature"));
}

#[test]
fn the_usage_errors_exit_two() {
    assert_eq!(nyx(&["check"]).status.code(), Some(2));
    assert_eq!(nyx(&["run", "x.jsonl", "--nope"]).status.code(), Some(2));
    assert_eq!(nyx(&["check", "no_such_file.jsonl"]).status.code(), Some(2));
}

#[test]
fn api_list_and_show_print_the_reference_of_the_catalog() {
    let o = nyx(&["api", "list"]);
    assert_eq!(o.status.code(), Some(0));
    let out = text(&o.stdout);
    assert!(
        out.lines()
            .any(|l| l.starts_with("set_param") && l.contains("edit")),
        "{out}"
    );
    assert!(out.lines().count() > 80, "every command is listed");
    let j: serde_json::Value =
        serde_json::from_str(&text(&nyx(&["api", "list", "--json"]).stdout)).unwrap();
    assert_eq!(j.as_array().unwrap().len(), out.lines().count());

    let o = nyx(&["api", "show", "set_param"]);
    assert_eq!(o.status.code(), Some(0));
    // the page is the file in docs/api, byte for byte
    let file = std::fs::read_to_string(root().join("docs/api/set_param.md"))
        .unwrap()
        .replace("\r\n", "\n");
    assert_eq!(text(&o.stdout), file);
    let j: serde_json::Value =
        serde_json::from_str(&text(&nyx(&["api", "show", "set_param", "--json"]).stdout)).unwrap();
    assert_eq!(j["example"]["cmd"], "set_param");
    assert!(j["schema"]["properties"]["value"].is_object());

    let o = nyx(&["api", "show", "set_parm"]);
    assert_eq!(o.status.code(), Some(2));
    assert!(
        text(&o.stderr).contains("did you mean set_param"),
        "{}",
        text(&o.stderr)
    );
    assert_eq!(nyx(&["api"]).status.code(), Some(2));
    assert_eq!(nyx(&["api", "frob"]).status.code(), Some(2));
}

#[test]
fn the_program_answers_job_as_a_worker_and_never_opens_a_window() {
    // no folder: the usage, exit 2, at once (a window would not exit)
    let o = nyx(&["--job"]);
    assert_eq!(o.status.code(), Some(2), "{}", text(&o.stderr));
    // a real job, as an engine writes it: the project, the materials of its library and the chain; the answer is on stdout, the results in a file
    let dir = tmp("job");
    std::fs::copy(
        root().join("examples/01_capacitor.nyx.json"),
        dir.join("project.nyx.json"),
    )
    .unwrap();
    let engine = nyx_engine::Engine::new();
    let lib = engine.library().unwrap();
    let job = serde_json::json!({ "targets": ["dfs"], "materials": nyx_engine::worker::material_texts(&lib) });
    std::fs::write(dir.join("job.json"), job.to_string()).unwrap();
    // the worker ends when its standard input closes, so the parent keeps it open while it reads
    let mut child = Command::new(env!("CARGO_BIN_EXE_nyx"))
        .args(["--job", dir.to_str().unwrap()])
        .current_dir(root())
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .expect("the nyx program");
    let mut out = String::new();
    std::io::Read::read_to_string(child.stdout.as_mut().unwrap(), &mut out).unwrap();
    let status = child.wait().unwrap();
    assert_eq!(status.code(), Some(0), "{out}");
    let done = out
        .lines()
        .filter_map(|l| l.strip_prefix(nyx_engine::worker::PREFIX))
        .filter_map(|l| serde_json::from_str::<serde_json::Value>(l).ok())
        .find_map(|m| m.get("done").cloned())
        .unwrap_or_else(|| panic!("no done message in: {out}"));
    assert_eq!(done["ok"], true, "{done}");
    assert_eq!(done["has_results"], true);
    assert!(dir.join("results.h5").is_file());
}

// ------------------------------------------------------------------------------------------------------------------------ scripts (S4, ADR 93)

/// The script worker is built with the workspace and sits next to `nyx`; a run of `-p nyx` alone may not have built it.
fn need_worker() {
    let exe = PathBuf::from(env!("CARGO_BIN_EXE_nyx"));
    let w = exe
        .parent()
        .unwrap()
        .join(format!("nyx-script-worker{}", std::env::consts::EXE_SUFFIX));
    assert!(w.is_file(), "{} is missing: build it with `cargo build --release -p nyx-script` (a workspace test run builds it)", w.display());
}

#[test]
fn a_script_is_checked_against_the_commands_before_it_runs() {
    need_worker();
    let dir = tmp("script-check");
    let good = dir.join("good.nys");
    std::fs::write(
        &good,
        "nyx.project_new(dim=2, title='t')\nnyx.set_param(name='w', value=5e-7)\n",
    )
    .unwrap();
    let o = nyx(&["check", good.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    assert!(text(&o.stdout).contains("nothing was run"));

    let bad = dir.join("bad.nys");
    std::fs::write(
        &bad,
        "nyx.project_new(dim=2)\nnyx.solve_runn(physics='ems')\n",
    )
    .unwrap();
    let o = nyx(&["check", bad.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2));
    let err = text(&o.stderr);
    assert!(
        err.contains("solve_runn") && err.contains("bad.nys:2"),
        "{err}"
    );
    // `run` checks first: the script fails the static check (exit 2) and nothing ran
    let o = nyx(&["run", bad.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2), "{}", text(&o.stderr));
}

#[test]
fn a_script_runs_prints_returns_and_is_stopped_by_its_limits() {
    need_worker();
    let dir = tmp("script-run");
    let f = dir.join("ok.nys");
    std::fs::write(&f, "nyx.project_new(dim=3, title='t')\nprint('hello from a script')\nnyx.project_info()['dim']\n").unwrap();
    let o = nyx(&["run", f.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    let out = text(&o.stdout);
    assert!(
        out.contains("hello from a script")
            && out.contains("3")
            && out.contains("2 engine commands"),
        "{out}"
    );
    let j = nyx(&["run", f.to_str().unwrap(), "--json"]);
    let v: serde_json::Value =
        serde_json::from_str(text(&j.stdout).lines().last().unwrap()).expect("a JSON result");
    assert_eq!(v["value"], 3);
    assert_eq!(v["calls"], 2);

    let spin = dir.join("spin.nys");
    std::fs::write(&spin, "while True:\n    pass\n").unwrap();
    let o = nyx(&["run", spin.to_str().unwrap(), "--seconds", "1"]);
    assert_eq!(o.status.code(), Some(1));
    // a script cannot write outside its folder: the guard answers with the command and the argument
    let esc = dir.join("escape.nys");
    std::fs::write(
        &esc,
        "nyx.project_new(dim=2)\nnyx.project_save(path='../escaped.nyx.json')\n",
    )
    .unwrap();
    let o = nyx(&["run", esc.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(1));
    assert!(
        text(&o.stderr).contains("project_save"),
        "{}",
        text(&o.stderr)
    );
    assert!(!dir.parent().unwrap().join("escaped.nyx.json").exists());
}

#[test]
fn api_stubs_prints_the_type_stub_of_the_nyx_object() {
    let o = nyx(&["api", "stubs"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    let out = text(&o.stdout);
    assert!(
        out.contains("class _Nyx:")
            && out.contains("def solve_run(self")
            && out.contains("nyx: _Nyx"),
        "{}",
        &out[..out.len().min(400)]
    );
}

#[test]
fn material_cli_lists_shows_and_imports_offline() {
    let list = nyx(&["material", "list"]);
    assert_eq!(list.status.code(), Some(0), "{}", text(&list.stderr));
    let out = text(&list.stdout);
    assert!(
        out.contains("silicon_salzberg") && out.contains("aluminium_sc_emft"),
        "{out}"
    );

    let remote = nyx(&[
        "material",
        "list",
        "--remote",
        "--domain",
        "photonics",
        "--json",
    ]);
    assert_eq!(remote.status.code(), Some(0), "{}", text(&remote.stderr));
    let r_json: serde_json::Value = serde_json::from_str(&text(&remote.stdout)).unwrap();
    let arr = r_json.as_array().unwrap();
    assert!(!arr.is_empty() && arr.iter().all(|r| r["domain"] == "photonics"));

    let show = nyx(&["material", "show", "silicon_salzberg"]);
    assert_eq!(show.status.code(), Some(0), "{}", text(&show.stderr));
    assert!(text(&show.stdout).contains("Salzberg"));

    let dir = tmp("material-import");
    let raw = dir.join("si_test.yml");
    let out_toml = dir.join("si_test.toml");
    std::fs::write(
        &raw,
        "REFERENCES: \"Synthetic test\"\nDATA:\n  - type: formula 1\n    wavelength_range: 1.0 2.0\n    coefficients: 0 10.6684293 0.301516485 0.0030434748 1.13475115\n",
    )
    .unwrap();
    let imp = nyx(&[
        "material",
        "import",
        "rii",
        raw.to_str().unwrap(),
        "--name",
        "si_test",
        "--extends",
        "silicon",
        "--out",
        out_toml.to_str().unwrap(),
    ]);
    assert_eq!(imp.status.code(), Some(0), "{}", text(&imp.stderr));
    let saved = std::fs::read_to_string(&out_toml).unwrap();
    assert!(
        saved.contains("extends = \"silicon\"") && saved.contains("UNVERIFIED"),
        "{saved}"
    );

    let eval = nyx(&[
        "material",
        "eval",
        "niobium_sc",
        "--temp",
        "0.02",
        "--freq",
        "5e9",
        "--json",
    ]);
    assert_eq!(eval.status.code(), Some(0), "{}", text(&eval.stderr));
    let ev_json: serde_json::Value = serde_json::from_str(&text(&eval.stdout)).unwrap();
    assert!(ev_json["superconducting"]["l_k_sq_h_sq"].as_f64().unwrap() > 0.0);

    let bcs = nyx(&[
        "material",
        "bcs",
        "niobium_sc",
        "--freq",
        "5e9",
        "--temp",
        "0.02",
        "--thickness",
        "100e-9",
        "--json",
    ]);
    assert_eq!(bcs.status.code(), Some(0), "{}", text(&bcs.stderr));
    let bcs_json: serde_json::Value = serde_json::from_str(&text(&bcs.stdout)).unwrap();
    assert!(bcs_json["r_s_ohm_sq"].as_f64().unwrap() >= 8.0e-9);

    let search = nyx(&["material", "search", "silicon", "--json"]);
    assert_eq!(search.status.code(), Some(0), "{}", text(&search.stderr));
    let s_json: serde_json::Value = serde_json::from_str(&text(&search.stdout)).unwrap();
    assert!(!s_json["catalog_matches"].as_array().unwrap().is_empty());

    assert_eq!(nyx(&["material"]).status.code(), Some(2));
    assert_eq!(
        nyx(&["material", "show", "silicon_salzbergg"])
            .status
            .code(),
        Some(2)
    );
    assert_eq!(nyx(&["material", "unknown"]).status.code(), Some(2));
}

#[test]
fn version_and_help_exit_zero_headlessly() {
    for flag in ["--version", "-V"] {
        let o = nyx(&[flag]);
        assert_eq!(o.status.code(), Some(0), "{flag}: {}", text(&o.stderr));
        let out = text(&o.stdout);
        assert!(out.starts_with("nyx "), "{flag}: {out}");
    }
    for flag in ["--help", "-h"] {
        let o = nyx(&[flag]);
        assert_eq!(o.status.code(), Some(0), "{flag}: {}", text(&o.stderr));
        let out = text(&o.stdout);
        assert!(
            out.contains("Usage:") && out.contains("--batch"),
            "{flag}: {out}"
        );
    }
}

#[test]
fn run_sandbox_confines_jsonl_paths_without_breaking_default_cwd_runs() {
    let dir = tmp("jsonl-sandbox");
    let sub = dir.join("work");
    std::fs::create_dir_all(&sub).unwrap();
    let esc = sub.join("escape.jsonl");
    std::fs::write(
        &esc,
        "{\"cmd\":\"project_new\",\"args\":{\"dim\":2,\"title\":\"sb\"}}\n{\"cmd\":\"project_save\",\"args\":{\"path\":\"../outside.nyx.json\"}}\n",
    )
    .unwrap();
    for flag in ["--sandbox", "--strict-paths"] {
        let o = nyx(&["run", esc.to_str().unwrap(), flag]);
        assert_eq!(o.status.code(), Some(1), "{flag}: {}", text(&o.stderr));
        assert!(
            !dir.join("outside.nyx.json").exists(),
            "{flag} wrote outside sandbox"
        );
    }

    let ok = sub.join("inside.jsonl");
    std::fs::write(
        &ok,
        "{\"cmd\":\"project_new\",\"args\":{\"dim\":2,\"title\":\"ok\"}}\n{\"cmd\":\"project_save\",\"args\":{\"path\":\"saved.nyx.json\"}}\n",
    )
    .unwrap();
    let o = nyx(&["run", ok.to_str().unwrap(), "--sandbox"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    assert!(sub.join("saved.nyx.json").is_file());
}

#[test]
fn run_nys_param_params_and_streaming_print_work_without_duplication() {
    let dir = tmp("nys-params");
    let script = dir.join("p.nys");
    std::fs::write(
        &script,
        "print('PARAM_LINE', params['w'], params['tag'], params['count'], params['flag'])\nnyx.project_new(dim=2, title='p7')\nnyx.set_param(name='w', value=params['w'])\nparams['count'] + 10\n",
    )
    .unwrap();

    let o = nyx(&[
        "run",
        script.to_str().unwrap(),
        "--params",
        r#"{"count": 3, "flag": true}"#,
        "--param",
        "w=4.5e-7",
        "--param",
        "tag=silicon",
        "--param",
        "count=5",
    ]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    let out = text(&o.stdout);
    let matches: Vec<_> = out
        .match_indices("PARAM_LINE 4.5e-07 silicon 5 True")
        .collect();
    assert_eq!(
        matches.len(),
        1,
        "streamed print must appear exactly once, got: {out:?}"
    );
    assert!(
        out.contains("\n15\n") || out.contains("\r\n15\r\n") || out.contains("15"),
        "{out}"
    );

    let j = nyx(&[
        "run",
        script.to_str().unwrap(),
        "--param",
        "w=5e-7",
        "--param",
        "tag=sio2",
        "--param",
        "count=7",
        "--param",
        "flag=false",
        "--json",
    ]);
    assert_eq!(j.status.code(), Some(0), "{}", text(&j.stderr));
    let v: serde_json::Value = serde_json::from_str(&text(&j.stdout)).expect("json output");
    assert_eq!(v["value"], 17);
    assert_eq!(
        v["printed"],
        serde_json::json!(["PARAM_LINE 5e-07 sio2 7 False"])
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn broken_pipe_exits_zero_without_panic() {
    use std::io::Read;
    use std::process::Stdio;

    let mut child = Command::new(env!("CARGO_BIN_EXE_nyx"))
        .args(["api", "list"])
        .current_dir(root())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn nyx api list");

    let mut stdout = child.stdout.take().expect("piped stdout");
    let mut head = [0u8; 8];
    let _ = stdout.read(&mut head);
    drop(stdout);

    let out = child.wait_with_output().expect("wait nyx api list");
    let stderr = text(&out.stderr);
    assert!(
        !stderr.contains("panicked") && !stderr.contains("BrokenPipe"),
        "broken pipe panicked: status={:?} stderr={stderr}",
        out.status.code()
    );
    assert_eq!(out.status.code(), Some(0), "stderr: {stderr}");
}

#[test]
fn run_workflow_store_fields_final_mutual_exclusion_and_store_cli_e2e() {
    let dir = tmp("store-v2-cli");
    let ws = dir.join("ws");
    std::fs::create_dir_all(&ws).unwrap();

    let jobs_file = dir.join("two_solves.jsonl");
    let cmds = "\
{\"cmd\":\"project_open\",\"args\":{\"path\":\"examples/15_soi_wire.nyx.json\"}}\n\
{\"cmd\":\"set_param\",\"args\":{\"name\":\"w\",\"value\":4.5e-7}}\n\
{\"cmd\":\"solve_run\",\"args\":{}}\n\
{\"cmd\":\"set_param\",\"args\":{\"name\":\"w\",\"value\":5.5e-7}}\n\
{\"cmd\":\"solve_run\",\"args\":{}}\n";
    std::fs::write(&jobs_file, cmds).unwrap();

    // Mutual exclusion --no-store + --store-fields must exit 2
    let conflict = nyx(&[
        "run",
        jobs_file.to_str().unwrap(),
        "--workspace",
        ws.to_str().unwrap(),
        "--no-store",
        "--store-fields",
        "none",
    ]);
    assert_eq!(
        conflict.status.code(),
        Some(2),
        "{}",
        text(&conflict.stderr)
    );

    // --workflow + --store-fields final keeps only newest run's blobs/<rid>.h5 at finish
    let run_final = nyx(&[
        "run",
        jobs_file.to_str().unwrap(),
        "--workspace",
        ws.to_str().unwrap(),
        "--workflow",
        "cap-study",
        "--store-fields",
        "final",
    ]);
    assert_eq!(
        run_final.status.code(),
        Some(0),
        "{}",
        text(&run_final.stderr)
    );

    let wf_dir = ws.join("workflows/cap-study");
    assert!(wf_dir.join("workflow.json").is_file());
    assert!(wf_dir.join("runs.jsonl").is_file());
    let h5_count = std::fs::read_dir(wf_dir.join("blobs"))
        .map(|rd| {
            rd.flatten()
                .filter(|e| e.path().extension().and_then(|s| s.to_str()) == Some("h5"))
                .count()
        })
        .unwrap_or(0);
    assert_eq!(h5_count, usize::from(cfg!(feature = "hdf5")));

    // Repeat with --store-fields fields -> 2 more solves -> total 3 .h5 blobs
    let run_fields = nyx(&[
        "run",
        jobs_file.to_str().unwrap(),
        "--workspace",
        ws.to_str().unwrap(),
        "--workflow",
        "cap-study",
        "--store-fields",
        "fields",
    ]);
    assert_eq!(
        run_fields.status.code(),
        Some(0),
        "{}",
        text(&run_fields.stderr)
    );

    // `nyx store usage` reports exact workflow runs and HDF5 blobs
    let usage = nyx(&["store", "usage", ws.to_str().unwrap(), "--json"]);
    assert_eq!(usage.status.code(), Some(0), "{}", text(&usage.stderr));
    let ujson: serde_json::Value =
        serde_json::from_str(&text(&usage.stdout)).expect("store usage json");
    assert_eq!(ujson["runs"].as_u64(), Some(4));
    if cfg!(feature = "hdf5") {
        assert_eq!(ujson["runs_with_h5"].as_u64(), Some(3));
        assert!(ujson["blobs_h5_bytes"].as_u64().unwrap_or(0) > 0);

        // `nyx store prune --repack` losslessly rewrites surviving blobs into v5 `L4ShuffleDeflatePacked`.
        let repack = nyx(&[
            "store",
            "prune",
            ws.to_str().unwrap(),
            "--repack",
            "--yes",
            "--json",
        ]);
        assert_eq!(repack.status.code(), Some(0), "{}", text(&repack.stderr));
        let rjson: serde_json::Value =
            serde_json::from_str(&text(&repack.stdout)).expect("store repack json");
        assert_eq!(rjson["runs_affected"].as_u64(), Some(3));
    }

    // `nyx store prune --strip-fields --keep-last 1` strips old blobs and preserves all 4 runs
    let prune = nyx(&[
        "store",
        "prune",
        ws.to_str().unwrap(),
        "--strip-fields",
        "--keep-last",
        "1",
        "--yes",
        "--json",
    ]);
    assert_eq!(prune.status.code(), Some(0), "{}", text(&prune.stderr));
    let pjson: serde_json::Value =
        serde_json::from_str(&text(&prune.stdout)).expect("store prune json");
    if cfg!(feature = "hdf5") {
        assert_eq!(pjson["runs_affected"].as_u64(), Some(2));
        assert!(pjson["bytes_reclaimed"].as_u64().unwrap_or(0) > 0);
    }

    let usage_after = nyx(&["store", "usage", ws.to_str().unwrap(), "--json"]);
    assert_eq!(usage_after.status.code(), Some(0));
    let ua_json: serde_json::Value =
        serde_json::from_str(&text(&usage_after.stdout)).expect("usage after json");
    assert_eq!(ua_json["runs"].as_u64(), Some(4));
    assert_eq!(
        ua_json["runs_with_h5"].as_u64(),
        Some(u64::from(cfg!(feature = "hdf5")))
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn ws21_version_vv_material_paths_and_embedded_isolation_precedence() {
    let vv = nyx(&["-VV"]);
    assert_eq!(vv.status.code(), Some(0), "{}", text(&vv.stderr));
    let vv_out = text(&vv.stdout);
    assert!(vv_out.contains("materials:"), "{vv_out}");
    assert!(vv_out.contains("materials_precedence:"), "{vv_out}");
    assert!(vv_out.contains("embedded"), "{vv_out}");

    // Copy `nyx` executable into an isolated directory with NO disk `materials/` anywhere in ancestors.
    let dir = tmp("ws21-isolated");
    let bin_dir = dir.join("install_root").join("bin");
    std::fs::create_dir_all(&bin_dir).unwrap();
    let exe_name = if cfg!(windows) { "nyx.exe" } else { "nyx" };
    let isolated_exe = bin_dir.join(exe_name);
    if std::fs::hard_link(env!("CARGO_BIN_EXE_nyx"), &isolated_exe).is_err() {
        std::fs::copy(env!("CARGO_BIN_EXE_nyx"), &isolated_exe).unwrap();
    }

    let ws_dir = dir.join("workspace");
    std::fs::create_dir_all(&ws_dir).unwrap();

    let run_isolated = |args: &[&str], nyx_materials: &std::ffi::OsStr, label: &str| {
        for attempt in 0..10u64 {
            match Command::new(&isolated_exe)
                .args(args)
                .current_dir(&dir)
                .env("NYX_MATERIALS", nyx_materials)
                .env("NYX_WORKSPACE", &ws_dir)
                .output()
            {
                Ok(out) => return out,
                Err(e) if e.kind() == std::io::ErrorKind::ExecutableFileBusy && attempt < 9 => {
                    std::thread::sleep(std::time::Duration::from_millis(15 * (attempt + 1)));
                }
                Err(e) => panic!("{label}: {e}"),
            }
        }
        unreachable!()
    };

    let paths_out = run_isolated(
        &["material", "paths", "--json"],
        std::ffi::OsStr::new(""),
        "isolated nyx material paths",
    );
    assert_eq!(
        paths_out.status.code(),
        Some(0),
        "{}",
        text(&paths_out.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_str(&text(&paths_out.stdout)).expect("material paths JSON");
    assert!(
        report["embedded_count"].as_u64().unwrap_or(0) >= 47,
        "{report}"
    );
    assert!(
        report["precedence"]
            .as_str()
            .unwrap_or("")
            .starts_with("embedded <"),
        "{report}"
    );
    assert_eq!(
        report["active_dirs"].as_array().map(|a| a.len()),
        Some(0),
        "expected embedded-only when no disk directories exist: {report}"
    );

    // Embedded `air`, `silicon`, and `sapphire` must resolve cleanly with zero missing-directory noise.
    for mat in ["air", "silicon", "sapphire"] {
        let show = run_isolated(
            &["material", "show", mat, "--json"],
            std::ffi::OsStr::new(""),
            "isolated nyx material show",
        );
        assert_eq!(
            show.status.code(),
            Some(0),
            "mat={mat}: {}",
            text(&show.stderr)
        );
        let stderr = text(&show.stderr);
        assert!(
            !stderr.contains("does not exist"),
            "unexpected missing-dir note for {mat}: {stderr}"
        );
    }

    // Precedence check: embedded < install_root/materials < NYX_MATERIALS < <workspace>/materials.
    let install_mats = dir.join("install_root").join("materials");
    let env_mats = dir.join("env_mats");
    let ws_mats = ws_dir.join("materials");
    for d in [&install_mats, &env_mats, &ws_mats] {
        std::fs::create_dir_all(d).unwrap();
    }
    std::fs::write(
        install_mats.join("silicon.toml"),
        "format = 2\nname = \"silicon\"\n[dielectric]\neps_r = 10.1\n",
    )
    .unwrap();
    let show_inst = run_isolated(
        &["material", "show", "silicon", "--json"],
        std::ffi::OsStr::new(""),
        "isolated nyx material show install_root",
    );
    let v_inst: serde_json::Value = serde_json::from_str(&text(&show_inst.stdout)).unwrap();
    assert!(
        v_inst.to_string().contains("10.1"),
        "expected install override eps_r 10.1 in {v_inst}"
    );

    std::fs::write(
        env_mats.join("silicon.toml"),
        "format = 2\nname = \"silicon\"\n[dielectric]\neps_r = 20.2\n",
    )
    .unwrap();
    let show_env = run_isolated(
        &["material", "show", "silicon", "--json"],
        env_mats.as_os_str(),
        "isolated nyx material show NYX_MATERIALS",
    );
    let v_env: serde_json::Value = serde_json::from_str(&text(&show_env.stdout)).unwrap();
    assert!(
        v_env.to_string().contains("20.2"),
        "expected NYX_MATERIALS override eps_r 20.2 in {v_env}"
    );

    std::fs::write(
        ws_mats.join("silicon.toml"),
        "format = 2\nname = \"silicon\"\n[dielectric]\neps_r = 30.3\n",
    )
    .unwrap();
    let show_ws = run_isolated(
        &["material", "show", "silicon", "--json"],
        env_mats.as_os_str(),
        "isolated nyx material show workspace",
    );
    let v_ws: serde_json::Value = serde_json::from_str(&text(&show_ws.stdout)).unwrap();
    assert!(
        v_ws.to_string().contains("30.3"),
        "expected workspace/materials override eps_r 30.3 in {v_ws}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn ws24_run_jsonl_streams_events_and_rejects_json_combination() {
    let dir = tmp("ws24-jsonl");
    let good = dir.join("good.jsonl");
    std::fs::write(
        &good,
        "{\"cmd\":\"project_new\",\"args\":{\"dim\":2,\"title\":\"jsonl-ok\"}}\n\
         {\"cmd\":\"add_rect\",\"args\":{\"name\":\"box\",\"min\":[0.0,0.0],\"max\":[1.0,1.0]}}\n",
    )
    .unwrap();

    // Combining --json and --jsonl must exit 2.
    let conflict = nyx(&["run", good.to_str().unwrap(), "--json", "--jsonl"]);
    assert_eq!(
        conflict.status.code(),
        Some(2),
        "{}",
        text(&conflict.stderr)
    );

    // check --jsonl must exit 2.
    let chk_jsonl = nyx(&["check", good.to_str().unwrap(), "--jsonl"]);
    assert_eq!(
        chk_jsonl.status.code(),
        Some(2),
        "{}",
        text(&chk_jsonl.stderr)
    );

    // Command list --jsonl emits command + done events with ts_ms.
    let ok = nyx(&["run", good.to_str().unwrap(), "--jsonl"]);
    assert_eq!(ok.status.code(), Some(0), "{}", text(&ok.stderr));
    let lines: Vec<serde_json::Value> = text(&ok.stdout)
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).expect("valid jsonl line"))
        .collect();
    assert_eq!(lines.len(), 3, "{lines:?}");
    assert_eq!(lines[0]["event"], "command");
    assert_eq!(lines[0]["cmd"], "project_new");
    assert!(lines[0]["ts_ms"].as_u64().is_some());
    assert_eq!(lines[1]["event"], "command");
    assert_eq!(lines[1]["cmd"], "add_rect");
    assert_eq!(lines[2]["event"], "done");
    assert_eq!(lines[2]["ok"], true);

    // Failing runtime command (--no-check bypasses static pre-check) emits error + done(ok=false) and exits 1.
    let bad_cmd = dir.join("bad_cmd.jsonl");
    std::fs::write(
        &bad_cmd,
        "{\"cmd\":\"project_new\",\"args\":{\"dim\":2,\"title\":\"fail\"}}\n\
         {\"cmd\":\"set_material\",\"args\":{\"physics\":\"dfs\",\"region\":\"missing\",\"material\":{\"eps_r\":1.0}}}\n",
    )
    .unwrap();
    let precheck_fail = nyx(&["run", bad_cmd.to_str().unwrap(), "--jsonl"]);
    assert_eq!(
        precheck_fail.status.code(),
        Some(2),
        "{}",
        text(&precheck_fail.stderr)
    );
    let fail = nyx(&["run", bad_cmd.to_str().unwrap(), "--no-check", "--jsonl"]);
    assert_eq!(fail.status.code(), Some(1), "{}", text(&fail.stderr));
    let fail_lines: Vec<serde_json::Value> = text(&fail.stdout)
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).expect("valid fail jsonl"))
        .collect();
    assert!(
        fail_lines.iter().any(|e| e["event"] == "error"),
        "expected error event in {fail_lines:?}"
    );
    assert_eq!(
        fail_lines.last().and_then(|e| e["ok"].as_bool()),
        Some(false),
        "{fail_lines:?}"
    );

    if nyx_script::find_worker().is_some() {
        let script = dir.join("hello.nys");
        std::fs::write(&script, "print('hello-jsonl')\n2 + 3\n").unwrap();
        let sr = nyx(&["run", script.to_str().unwrap(), "--jsonl"]);
        assert_eq!(sr.status.code(), Some(0), "{}", text(&sr.stderr));
        let slines: Vec<serde_json::Value> = text(&sr.stdout)
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| serde_json::from_str(l).expect("valid script jsonl"))
            .collect();
        assert!(
            slines
                .iter()
                .any(|e| e["event"] == "print" && e["text"] == "hello-jsonl"),
            "expected print event in {slines:?}"
        );
        assert_eq!(
            slines.last().and_then(|e| e["event"].as_str()),
            Some("done")
        );
        assert_eq!(slines.last().and_then(|e| e["ok"].as_bool()), Some(true));
        assert_eq!(slines.last().and_then(|e| e["value"].as_i64()), Some(5));
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[cfg(windows)]
#[test]
fn ws24_nyx_com_launcher_propagates_output_live_disk_growth_and_exit_codes() {
    use std::process::Stdio;
    use std::time::{Duration, Instant};

    let dir = tmp("ws24-win-com");
    let bin_dir = dir.join("bin");
    std::fs::create_dir_all(&bin_dir).unwrap();
    let nyx_dst = bin_dir.join("nyx.exe");
    let com_dst = bin_dir.join("nyx.com");
    std::fs::copy(env!("CARGO_BIN_EXE_nyx"), &nyx_dst).unwrap();
    std::fs::copy(env!("CARGO_BIN_EXE_nyx_com"), &com_dst).unwrap();

    // 1. --version through nyx.com prints synchronously with exit code 0.
    let ver = Command::new(&com_dst)
        .args(["--version"])
        .current_dir(root())
        .output()
        .expect("run nyx.com --version");
    assert_eq!(ver.status.code(), Some(0), "{}", text(&ver.stderr));
    assert!(
        text(&ver.stdout).starts_with("nyx "),
        "{}",
        text(&ver.stdout)
    );

    // 2. check exits 0 cleanly and exits 2 on bad command list via nyx.com.
    let chk_ok = Command::new(&com_dst)
        .args(["check", "tools/workflows/w1_soi_width.jsonl"])
        .current_dir(root())
        .output()
        .expect("run nyx.com check");
    assert_eq!(chk_ok.status.code(), Some(0), "{}", text(&chk_ok.stderr));
    assert!(
        text(&chk_ok.stdout).contains("6 mesh build(s)"),
        "{}",
        text(&chk_ok.stdout)
    );

    let bad = dir.join("bad.jsonl");
    std::fs::write(&bad, "{invalid json\n").unwrap();
    let chk_bad = Command::new(&com_dst)
        .args(["check", bad.to_str().unwrap()])
        .current_dir(root())
        .output()
        .expect("run nyx.com check bad");
    assert_eq!(chk_bad.status.code(), Some(2));

    // 3. Redirected disk file run shows live >0 byte growth BEFORE exit via FlushFileBuffers.
    let run_list = dir.join("live_solve.jsonl");
    std::fs::write(
        &run_list,
        "{\"cmd\":\"project_new\",\"args\":{\"dim\":2,\"title\":\"com-live\",\"h\":4e-8}}\n\
         {\"cmd\":\"add_rect\",\"args\":{\"name\":\"box\",\"min\":[-1e-6,-1e-6],\"max\":[1e-6,1e-6]}}\n\
         {\"cmd\":\"add_rect\",\"args\":{\"name\":\"core\",\"min\":[-2.5e-7,-1.1e-7],\"max\":[2.5e-7,1.1e-7]}}\n\
         {\"cmd\":\"add_overlay\",\"args\":{\"regions\":[{\"name\":\"air\",\"input\":\"box\"},{\"name\":\"si\",\"input\":\"core\"}]}}\n\
         {\"cmd\":\"add_physics\",\"args\":{\"physics\":\"ems\",\"study\":\"modes\",\"study_params\":{\"freq\":1.934e14,\"n_modes\":2,\"n_target\":2.5},\"order\":2}}\n\
         {\"cmd\":\"set_material\",\"args\":{\"physics\":\"ems\",\"region\":\"air\",\"material\":\"air\"}}\n\
         {\"cmd\":\"set_material\",\"args\":{\"physics\":\"ems\",\"region\":\"si\",\"material\":\"silicon\"}}\n\
         {\"cmd\":\"solve_run\",\"args\":{}}\n",
    )
    .unwrap();
    let out_file_path = dir.join("redirected_stdout.log");
    let out_file = std::fs::File::create(&out_file_path).unwrap();
    let mut child = Command::new(&com_dst)
        .args(["run", run_list.to_str().unwrap(), "--jsonl"])
        .current_dir(root())
        .stdout(Stdio::from(out_file))
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn nyx.com run redirected to disk");

    let mut observed_running = false;
    let mut observed_live_bytes = 0u64;
    let deadline = Instant::now() + Duration::from_secs(60);
    let status = loop {
        match child.try_wait().expect("poll nyx.com child") {
            Some(st) => break st,
            None => {
                observed_running = true;
                if let Ok(meta) = std::fs::metadata(&out_file_path) {
                    observed_live_bytes = observed_live_bytes.max(meta.len());
                }
                assert!(
                    Instant::now() < deadline,
                    "timed out waiting for nyx.com solve"
                );
                std::thread::sleep(Duration::from_millis(20));
            }
        }
    };
    assert_eq!(status.code(), Some(0));
    let final_content = std::fs::read_to_string(&out_file_path).unwrap();
    assert!(!final_content.is_empty(), "redirected stdout was empty");
    if observed_running {
        assert!(
            observed_live_bytes > 0,
            "expected live >0 byte NTFS metadata update while nyx.com run was still executing"
        );
    }
    assert!(
        final_content
            .lines()
            .any(|l| l.contains("\"event\":\"done\"")),
        "{final_content}"
    );

    let _ = std::fs::remove_dir_all(&dir);
}
