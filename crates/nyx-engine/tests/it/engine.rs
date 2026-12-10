// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Behaviour of the engine core with stand-in physics (the real ones answer `NotYetMoved` until restructure phase 4): the project is built
//! through commands only (the strip, the rib and the ring of gate G5), meshed with the real mesher, solved through the `Physics` trait in
//! coupling order, cancelled, stored and reopened.
use nyx_engine::*;
use nyx_physics::*;
use serde_json::{json, Value};
use std::sync::Arc;

// ------------------------------------------------------------------------------------------------------ stand-in physics

/// `tst`: writes the label of the region of each material into a field `T`, resolves the selector of each condition, exports `T` as
/// `temperature`.
struct Tst;
impl Physics for Tst {
    fn id(&self) -> &'static str {
        "tst"
    }
    fn name(&self) -> &'static str {
        "Test physics"
    }
    fn studies(&self) -> Vec<StudyDesc> {
        vec![StudyDesc {
            kind: "const".into(),
            name: "Constant".into(),
            doc: "".into(),
            dims: Dims::Both,
            params: vec![],
        }]
    }
    fn bc_kinds(&self) -> Vec<BcDesc> {
        vec![BcDesc {
            kind: "fix".into(),
            name: "Fixed".into(),
            doc: "".into(),
            applies: Applies::Boundary,
            params: vec![ParamDesc::number("value", "Value", "", 0.0, "")],
        }]
    }
    fn properties(&self) -> Vec<PropDesc> {
        vec![PropDesc::new("k", "Conductivity", "W/m/K", PropKind::Scalar, &[], Some(1.0))]
    }
    fn params(&self) -> Vec<ParamDesc> {
        vec![]
    }
    fn fields(&self, _study: &str) -> Vec<FieldDesc> {
        vec![FieldDesc::new("T", "K", &[], "")]
    }
    fn exports(&self) -> Vec<FieldLink> {
        vec![FieldLink::new("tst.T", "temperature")]
    }
    fn imports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn validate(&self, _s: &ProblemSpec, _m: &Mesh) -> Result<(), Error> {
        Ok(())
    }
    fn sizing(&self, _s: &ProblemSpec, _library: Option<&std::sync::Arc<femcore::material::Library>>) -> Sizing {
        Sizing::default()
    }
    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, ctx: &mut Ctx) -> Result<SolveResult, Error> {
        let mut t = vec![0.0; 3];
        for region in spec.materials.keys() {
            let labels = ctx.resolver.domains(region)?;
            t.push(labels[0] as f64);
        }
        let mut n_boundary = 0;
        for bc in &spec.bcs {
            n_boundary += ctx.resolver.boundaries(&bc.on)?.len();
        }
        Ok(SolveResult {
            physics: "tst".into(),
            study: spec.study.kind.clone(),
            order: spec.order,
            dim: mesh.dim() as u8,
            dofs: mesh.n_cells(),
            seconds: 0.01,
            solutions: vec![Solution {
                label: "only".into(),
                fields: vec![Field::scalar("T", "K", t)],
                value: Some(1.0),
                ..Default::default()
            }],
            scalars: vec![
                ("boundary labels".into(), Scalar::Num(n_boundary as f64)),
                ("cells".into(), Scalar::Num(mesh.n_cells() as f64)),
            ],
            log: vec!["solved the stand-in".into()],
            ..Default::default()
        })
    }
}

/// `use`: imports `temperature` and reports the sum of what it got; proves the order of a chain and the value passing.
struct Use;
impl Physics for Use {
    fn id(&self) -> &'static str {
        "use"
    }
    fn name(&self) -> &'static str {
        "Importer"
    }
    fn studies(&self) -> Vec<StudyDesc> {
        vec![StudyDesc { kind: "sum".into(), name: "Sum".into(), doc: "".into(), dims: Dims::Both, params: vec![] }]
    }
    fn bc_kinds(&self) -> Vec<BcDesc> {
        vec![]
    }
    fn properties(&self) -> Vec<PropDesc> {
        vec![]
    }
    fn params(&self) -> Vec<ParamDesc> {
        vec![]
    }
    fn fields(&self, _study: &str) -> Vec<FieldDesc> {
        vec![FieldDesc::new("S", "", &[], "")]
    }
    fn exports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn imports(&self) -> Vec<FieldLink> {
        vec![FieldLink::new("use.T", "temperature")]
    }
    fn validate(&self, _s: &ProblemSpec, _m: &Mesh) -> Result<(), Error> {
        Ok(())
    }
    fn sizing(&self, _s: &ProblemSpec, _library: Option<&std::sync::Arc<femcore::material::Library>>) -> Sizing {
        Sizing::default()
    }
    fn solve(&self, _mesh: &Mesh, spec: &ProblemSpec, ctx: &mut Ctx) -> Result<SolveResult, Error> {
        let t = ctx.inputs.get("temperature").ok_or_else(|| Error::invalid("no temperature was imported"))?;
        Ok(SolveResult {
            physics: "use".into(),
            study: spec.study.kind.clone(),
            solutions: vec![Solution { label: "s".into(), ..Default::default() }],
            scalars: vec![("sum".into(), Scalar::Num(t.iter().sum()))],
            ..Default::default()
        })
    }
}

/// `slo`: runs until cancelled (at most 20 s).
struct Slo;
impl Physics for Slo {
    fn id(&self) -> &'static str {
        "slo"
    }
    fn name(&self) -> &'static str {
        "Slow"
    }
    fn studies(&self) -> Vec<StudyDesc> {
        vec![StudyDesc { kind: "wait".into(), name: "Wait".into(), doc: "".into(), dims: Dims::Both, params: vec![] }]
    }
    fn bc_kinds(&self) -> Vec<BcDesc> {
        vec![]
    }
    fn properties(&self) -> Vec<PropDesc> {
        vec![]
    }
    fn params(&self) -> Vec<ParamDesc> {
        vec![]
    }
    fn fields(&self, _study: &str) -> Vec<FieldDesc> {
        vec![]
    }
    fn exports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn imports(&self) -> Vec<FieldLink> {
        vec![]
    }
    fn validate(&self, _s: &ProblemSpec, _m: &Mesh) -> Result<(), Error> {
        Ok(())
    }
    fn sizing(&self, _s: &ProblemSpec, _library: Option<&std::sync::Arc<femcore::material::Library>>) -> Sizing {
        Sizing::default()
    }
    fn solve(&self, _mesh: &Mesh, _spec: &ProblemSpec, ctx: &mut Ctx) -> Result<SolveResult, Error> {
        for _ in 0..2000 {
            ctx.check()?;
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        Ok(SolveResult::default())
    }
}

fn test_engine() -> Engine {
    let mut r = Registry::new();
    r.register(Arc::new(Tst)).unwrap();
    r.register(Arc::new(Use)).unwrap();
    r.register(Arc::new(Slo)).unwrap();
    Engine::with(r, Arc::new(FemcoreMesher))
}

fn temp(tag: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("nyx-engine-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn call(e: &mut Engine, name: &str, args: Value) -> Value {
    e.call(name, &args).unwrap_or_else(|err| panic!("{name} failed: {err}"))
}

/// The strip of the SOI wire: oxide, silicon core, air above. Nothing but commands.
fn build_strip(e: &mut Engine) {
    call(e, "project_new", json!({ "title": "Strip", "h": 2e-7 }));
    call(e, "set_param", json!({ "name": "w", "value": 5e-7 }));
    call(e, "set_param", json!({ "name": "t", "value": 2.2e-7 }));
    call(e, "add_rect", json!({ "name": "window", "min": [-2e-6, -1.5e-6], "max": [2e-6, 1.5e-6] }));
    call(e, "add_rect", json!({ "name": "box", "min": [-2e-6, -1.5e-6], "max": [2e-6, 0.0] }));
    call(e, "add_rect", json!({ "name": "core", "min": ["-w/2", 0.0], "max": ["w/2", "t"] }));
    call(
        e,
        "add_overlay",
        json!({ "regions": [
        { "name": "air", "input": "window" }, { "name": "oxide", "input": "box" }, { "name": "silicon", "input": "core" } ] }),
    );
}

// ------------------------------------------------------------------------------------------------------ tests

#[test]
fn the_strip_is_built_meshed_and_solved_through_commands_alone() {
    let mut e = test_engine();
    build_strip(&mut e);
    let names = call(&mut e, "geometry_names", json!({}));
    let regions: Vec<&str> = names["regions"].as_array().unwrap().iter().map(|r| r["name"].as_str().unwrap()).collect();
    assert_eq!(regions, ["air", "oxide", "silicon"], "regions are numbered in overlay order");
    assert!(names["boundaries"].as_array().unwrap().len() >= 3);

    call(&mut e, "add_physics", json!({ "physics": "tst", "study": "const" }));
    call(&mut e, "set_material", json!({ "physics": "tst", "region": "silicon", "material": { "k": 150.0 } }));
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "tst", "on": "outer", "kind": "fix", "params": { "value": 293.0 } }),
    );
    let mesh = call(&mut e, "mesh_build", json!({}));
    assert!(mesh["mesh"]["cells"].as_u64().unwrap() > 50, "{mesh}");
    let solved = call(&mut e, "solve_run", json!({}));
    assert_eq!(solved["results"][0]["physics"], "tst");
    // the stand-in wrote the label of the region of the one material: silicon is region 3
    let field = call(&mut e, "result_field", json!({ "physics": "tst", "field": "T" }));
    assert_eq!(field["values"], json!([0.0, 0.0, 0.0, 3.0]));
    let info = call(&mut e, "result_info", json!({}));
    assert_eq!(info[0]["stale"], false);
    assert!(info[0]["solutions"][0]["fields"][0]["name"] == "T");
    // the condition `outer` resolved to boundary labels
    assert!(solved["results"][0]["scalars"].to_string().contains("boundary labels"));

    // an edit makes the result stale and the mesh not current, without any invalidation call
    call(&mut e, "set_param", json!({ "name": "w", "value": 6e-7 }));
    assert_eq!(call(&mut e, "result_info", json!({}))[0]["stale"], true);
    assert!(call(&mut e, "project_info", json!({}))["mesh"].is_null());
}

#[test]
fn the_rib_and_the_ring_are_built_and_meshed_through_commands_alone() {
    let mut e = test_engine();
    call(&mut e, "project_new", json!({ "title": "Rib", "h": 3e-7 }));
    call(&mut e, "add_rect", json!({ "name": "window", "min": [-2e-6, -1.5e-6], "max": [2e-6, 1.5e-6] }));
    call(&mut e, "add_rect", json!({ "name": "slab", "min": [-2e-6, 0.0], "max": [2e-6, 1e-7] }));
    call(&mut e, "add_rect", json!({ "name": "rib", "min": [-2.5e-7, 1e-7], "max": [2.5e-7, 3e-7] }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [
        { "name": "air", "input": "window" }, { "name": "slab", "input": "slab" }, { "name": "rib", "input": "rib" } ] }),
    );
    assert_eq!(call(&mut e, "mesh_build", json!({}))["mesh"]["regions"].as_array().unwrap().len(), 3);

    call(&mut e, "project_new", json!({ "title": "Ring", "h": 4e-7 }));
    call(&mut e, "add_rect", json!({ "name": "window", "min": [-8e-6, -8e-6], "max": [8e-6, 8e-6] }));
    call(&mut e, "add_circle", json!({ "name": "outer_disc", "center": [0.0, 0.0], "r": 5e-6 }));
    call(&mut e, "add_circle", json!({ "name": "inner_disc", "center": [0.0, 0.0], "r": 4.5e-6 }));
    call(&mut e, "add_difference", json!({ "name": "ring", "a": "outer_disc", "b": ["inner_disc"] }));
    call(
        &mut e,
        "add_overlay",
        json!({ "regions": [ { "name": "air", "input": "window" }, { "name": "ring", "input": "ring" } ] }),
    );
    let m = call(&mut e, "mesh_build", json!({}));
    assert_eq!(m["mesh"]["regions"].as_array().unwrap().len(), 2, "{m}");
    // editing by name: widen the ring by moving the inner disc
    call(&mut e, "update_feature", json!({ "name": "inner_disc", "fields": { "r": 4.0e-6 } }));
    assert_eq!(call(&mut e, "list_features", json!({}))["features"][2]["args"]["r"], 4.0e-6);
}

#[test]
fn refusals_leave_the_project_as_it_was_and_say_what_is_wrong() {
    let mut e = test_engine();
    build_strip(&mut e);
    let before = e.project().clone();
    let err = |e: &mut Engine, name: &str, a: Value| e.call(name, &a).unwrap_err().to_string();
    assert!(err(&mut e, "add_rect", json!({ "name": "box", "min": [0, 0], "max": [1, 1] })).contains("exists"));
    assert!(err(&mut e, "add_rect", json!({ "min": [0, 0] })).contains("needs `max`"));
    assert!(err(&mut e, "remove_feature", json!({ "name": "box" })).contains("is used by overlay1"));
    assert!(err(&mut e, "add_overlay", json!({ "regions": [{ "name": "x", "input": "core" }] }))
        .contains("only one Overlay"));
    assert!(err(&mut e, "add_union", json!({ "ids": ["nothing"] })).contains("no feature named 'nothing'"));
    assert!(err(&mut e, "rename_feature", json!({ "name": "core", "new_name": "a.b" })).contains("reserved"));
    assert!(err(&mut e, "frobnicate", json!({})).contains("list_commands"));
    assert!(err(&mut e, "add_physics", json!({ "physics": "zzz" })).contains("no physics 'zzz'"));
    assert!(err(&mut e, "set_material", json!({ "physics": "tst", "region": "silicon", "material": "x" }))
        .contains("the project has no physics 'tst'"));
    call(&mut e, "add_physics", json!({ "physics": "tst" }));
    assert!(err(&mut e, "set_material", json!({ "physics": "tst", "region": "nowhere", "material": "x" }))
        .contains("no region 'nowhere'"));
    assert_eq!(e.project().geometry, before.geometry, "no refused edit changed the geometry");
    // the project check names a property no physics reads
    call(&mut e, "set_material", json!({ "physics": "tst", "region": "silicon", "material": { "bogus": 1.0 } }));
    assert!(err(&mut e, "check_project", json!({})).contains("does not read a property 'bogus'"));
}

#[test]
fn a_coupled_chain_solves_in_order_and_passes_the_exported_field() {
    let mut e = test_engine();
    build_strip(&mut e);
    call(&mut e, "add_physics", json!({ "physics": "use", "study": "sum" }));
    call(&mut e, "add_physics", json!({ "physics": "tst" }));
    call(&mut e, "set_material", json!({ "physics": "tst", "region": "oxide", "material": { "k": 1.4 } }));
    let r = call(&mut e, "solve_run", json!({ "physics": ["use", "tst"] }));
    let order: Vec<&str> = r["results"].as_array().unwrap().iter().map(|x| x["physics"].as_str().unwrap()).collect();
    assert_eq!(order, ["tst", "use"], "the exporter is solved first");
    // tst wrote [0, 0, 0, 2] (oxide is region 2); use summed it
    let sum = call(&mut e, "result_info", json!({ "physics": "use" }))[0]["scalars"].clone();
    assert_eq!(sum[0][1], 2.0, "{sum}");
}

#[test]
fn a_running_solve_can_be_cancelled_and_the_cancelled_run_is_recorded() {
    let mut e = test_engine();
    build_strip(&mut e);
    call(&mut e, "add_physics", json!({ "physics": "slo", "study": "wait" }));
    let ws = temp("cancel");
    call(&mut e, "store_save", json!({ "workspace": ws.to_str().unwrap() }));
    let id = call(&mut e, "solve_run", json!({ "wait": false }))["job"].as_u64().unwrap();
    assert_eq!(call(&mut e, "job_status", json!({ "id": id }))["state"], "running");
    assert_eq!(call(&mut e, "job_cancel", json!({ "id": id }))["cancelled"], true);
    let err = e.call("job_wait", &json!({ "id": id })).unwrap_err();
    assert_eq!(err.code(), "cancelled");
    assert_eq!(call(&mut e, "job_status", json!({ "id": id }))["state"], "cancelled");
    let runs = call(&mut e, "store_runs", json!({}));
    assert_eq!(runs[0]["status"], "cancelled", "{runs}");
    // a second wait finds nothing to apply, and says so
    assert!(e.call("job_wait", &json!({ "id": id })).unwrap_err().to_string().contains("applied already"));
    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn polling_applies_a_finished_job_without_blocking() {
    let mut e = test_engine();
    build_strip(&mut e);
    let id = call(&mut e, "mesh_build", json!({ "wait": false }))["job"].as_u64().unwrap();
    let mut applied = vec![];
    for _ in 0..600 {
        applied = e.poll();
        if !applied.is_empty() {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    assert_eq!(applied.len(), 1);
    assert_eq!(applied[0].0, id);
    assert!(applied[0].1.as_ref().unwrap()["mesh"]["cells"].as_u64().unwrap() > 0);
    assert!(e.model().is_some());
}

#[test]
fn a_project_is_stored_solved_into_the_run_table_and_reopened() {
    let mut e = test_engine();
    build_strip(&mut e);
    call(&mut e, "add_physics", json!({ "physics": "tst", "study": "const" }));
    call(&mut e, "set_material", json!({ "physics": "tst", "region": "silicon", "material": { "k": 150.0 } }));
    let ws = temp("store");
    let saved = call(&mut e, "store_save", json!({ "workspace": ws.to_str().unwrap() }));
    let folder = std::path::PathBuf::from(saved["folder"].as_str().unwrap());
    assert_eq!(saved["version"], 1);

    call(&mut e, "solve_run", json!({}));
    let runs = call(&mut e, "store_runs", json!({}));
    assert_eq!(runs.as_array().unwrap().len(), 1);
    assert_eq!(runs[0]["status"], "ok");
    assert!(runs[0]["metrics"]["cells"].as_f64().unwrap() > 50.0);
    assert_eq!(runs[0]["params"]["w"], 5e-7, "numeric model parameters are the run's parameters");
    let rid = runs[0]["id"].as_str().unwrap();
    let blobs_dir = folder.join("blobs");
    // the fields of a run are HDF5 (ADR 62, 63): `blobs/<rid>.h5` in a build with the feature; there is never a JSON copy of the fields
    assert!(folder.join("runs.jsonl").is_file());
    assert!(!blobs_dir.join(format!("{rid}.log")).exists(), "successful run skips .log unless verbose_log is enabled");
    assert_eq!(blobs_dir.join(format!("{rid}.h5")).exists(), cfg!(feature = "hdf5"));
    assert!(!blobs_dir.join(format!("{rid}.xdmf")).exists());
    let any_json_result = std::fs::read_dir(&blobs_dir)
        .ok()
        .into_iter()
        .flatten()
        .filter_map(|e| e.ok())
        .any(|e| e.file_name().to_string_lossy().starts_with("result_"));
    assert!(!any_json_result, "no bulk data is stored as JSON");

    // an edit and a save is a new version; the card is made by the engine
    call(&mut e, "set_param", json!({ "name": "w", "value": 6e-7 }));
    let again = call(&mut e, "store_save", json!({}));
    assert_eq!((again["version"].clone(), again["changed"].clone()), (json!(2), json!(true)));
    let card = nyx_store::WorkflowDir::open_with(&folder, nyx_engine::store_link::card_of).unwrap().wf.experiments[0]
        .card
        .clone();
    assert!(card.summary.starts_with("2D · tst (const) · 3 regions"), "{}", card.summary);
    assert!(card.keywords.contains(&"silicon".to_string()));

    // reopen in a new engine: the same project
    let mut f = test_engine();
    call(&mut f, "store_open", json!({ "folder": folder.to_str().unwrap() }));
    assert_eq!(f.project(), e.project());
    assert_eq!(call(&mut f, "store_runs", json!({})).as_array().unwrap().len(), 1);
    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn the_project_json_is_stable_and_round_trips() {
    let mut e = test_engine();
    build_strip(&mut e);
    call(&mut e, "add_physics", json!({ "physics": "tst" }));
    let a = call(&mut e, "project_json", json!({}))["json"].as_str().unwrap().to_string();
    assert_eq!(a, e.project().to_json());
    let mut f = test_engine();
    call(&mut f, "project_load", json!({ "json": a.clone() }));
    assert_eq!(f.project(), e.project());
    assert_eq!(f.project().to_json(), a);
    let path = temp("file").join("p.nyx.json");
    call(&mut e, "project_save", json!({ "path": path.to_str().unwrap() }));
    call(&mut f, "project_new", json!({}));
    call(&mut f, "project_open", json!({ "path": path.to_str().unwrap() }));
    assert_eq!(f.project(), e.project());
    assert!(f
        .call("project_load", &json!({ "json": "{\"title\": 1}" }))
        .unwrap_err()
        .to_string()
        .contains("not a nyx project"));
}

#[test]
fn dfs_solves_the_strip_through_the_engine() {
    // restructure phase 4: the real `dfs` of this build solves through `Physics::solve`, with regions and the boundary selector resolved by
    // the engine's label map. A heat source in the silicon core, a fixed temperature on the outer boundary.
    let mut e = Engine::new();
    build_strip(&mut e);
    call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary" }));
    for (region, k, q) in [("air", 0.026, 0.0), ("oxide", 1.4, 0.0), ("silicon", 150.0, 1e13)] {
        call(&mut e, "set_material", json!({ "physics": "dfs", "region": region, "material": { "k": k, "Q": q } }));
    }
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 300.0 } }),
    );
    call(&mut e, "mesh_build", json!({}));
    let solved = call(&mut e, "solve_run", json!({}));
    assert_eq!(solved["results"][0]["physics"], "dfs");
    let field = call(&mut e, "result_field", json!({ "physics": "dfs", "field": "T" }));
    let t: Vec<f64> = field["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    let (lo, hi) = t.iter().fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
    assert!((lo - 300.0).abs() < 1e-6, "the boundary holds 300 K, the minimum is {lo}");
    assert!(hi > 300.0 + 1e-3, "the heated core is warmer than the boundary: {hi}");
    // a condition that belongs to another study of the same physics is refused with the reason
    call(&mut e, "add_condition", json!({ "physics": "dfs", "on": "outer", "kind": "ground" }));
    let err = e.call("solve_run", &json!({})).unwrap_err();
    assert_eq!(err.code(), "invalid", "{err}");
    assert!(err.to_string().contains("not a heat-transfer boundary condition"), "{err}");
    assert_eq!(e.registry().ids(), ["dfs", "ems", "sms"]);
    // the sibling physics are still skeletons until their phase 4 threads land; every physics is described from its descriptors
    for id in e.registry().ids() {
        let d = call(&mut e, "describe_physics", json!({ "physics": id }));
        assert!(!d["studies"].as_array().unwrap().is_empty());
    }
}

#[test]
fn every_geometry_operation_has_an_add_command_and_every_command_has_a_schema() {
    let e = Engine::new();
    let cat = e.catalog();
    let names: Vec<&str> = cat.iter().map(|c| c.name.as_str()).collect();
    let mut sorted = names.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), names.len(), "a command name is used twice");
    for d in nyx_engine::geomdesc::all() {
        assert!(names.contains(&nyx_engine::geomdesc::tool_name(d.kind).as_str()), "no command for {}", d.kind);
    }
    for c in &cat {
        assert_eq!(c.schema["type"], "object", "{}", c.name);
        assert!(!c.title.is_empty(), "{}", c.name);
    }
    // no command is in the catalog but unhandled: with no arguments each one succeeds or says what it needs
    for c in &cat {
        let mut e = Engine::new();
        if let Err(err) = e.call(&c.name, &json!({})) {
            assert!(!err.to_string().contains("there is no command"), "{} is in the catalog but not handled", c.name);
        }
    }
}

#[test]
fn base_library_changes_invalidate_problem_key_and_set_project_clears_checks() {
    let mut e = Engine::new();
    let bar = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/04_thermal_bar.nyx.json");
    call(&mut e, "project_open", json!({ "path": bar.to_str().unwrap() }));
    call(&mut e, "set_material", json!({ "physics": "dfs", "region": "plate", "material": "silicon" }));
    call(&mut e, "solve_run", json!({ "physics": "dfs" }));
    assert!(!e.is_stale("dfs"));
    let k1 = e.problem_key("dfs").unwrap();

    // Mutating base_library TOML content must invalidate problem_key and mark cached results stale
    let lib_dir = temp("base-lib-change");
    std::fs::write(
        lib_dir.join("silicon.toml"),
        "format = 1\nname = \"silicon\"\n[thermal]\nconductivity = \"999 W/(m*K)\"\n",
    )
    .unwrap();
    let new_lib = femcore::material::Library::load_dir(&lib_dir).unwrap();
    e.set_base_library(new_lib);
    let k2 = e.problem_key("dfs").unwrap();
    assert_ne!(k1, k2, "changing base_library TOMLs must change Engine::problem_key");
    assert!(e.is_stale("dfs"), "changing base_library TOMLs must mark result stale");

    // Replacing project via set_project must clear cached convergence checks (`self.checks`)
    let mut c = Engine::new();
    let cant = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/02_cantilever.nyx.json");
    call(&mut c, "project_open", json!({ "path": cant.to_str().unwrap() }));
    let saved_proj = c.project().clone();
    call(&mut c, "solve_run", json!({}));
    call(&mut c, "convergence_check", json!({ "physics": "sms", "factor": 0.6, "tolerance": 0.5 }));
    assert_eq!(c.validated("sms").state, nyx_engine::validated::Validation::Checked);

    // Calling set_project with the exact same Project clears cached checks; re-solving starts exploratory again
    c.set_project(saved_proj);
    call(&mut c, "solve_run", json!({}));
    assert_eq!(
        c.validated("sms").state,
        nyx_engine::validated::Validation::Exploratory,
        "set_project must clear self.checks"
    );
    let _ = std::fs::remove_dir_all(&lib_dir);
}

#[test]
fn p6_dfs_ems_seeding_thermo_optic_and_mode_volume() {
    let lib_dir = temp("p6-thermo-optic");
    std::fs::write(
        lib_dir.join("thermo_si.toml"),
        "format = 2\nname = \"thermo_si\"\nreference_temperature = \"300 K\"\n[thermal]\nconductivity = \"148 W/(m*K)\"\n[optical]\nmodel = \"constant\"\nn = 3.48\ndn_dT = \"1.87e-4 1/K\"\n",
    )
    .unwrap();
    std::fs::write(
        lib_dir.join("thermo_sio2.toml"),
        "format = 2\nname = \"thermo_sio2\"\nreference_temperature = \"300 K\"\n[thermal]\nconductivity = \"1.4 W/(m*K)\"\n[optical]\nmodel = \"constant\"\nn = 1.44\ndn_dT = \"1.0e-5 1/K\"\n",
    )
    .unwrap();
    let lib = femcore::material::Library::load_dir(&lib_dir).unwrap();

    let build_waveguide = |temp_k: f64| -> Engine {
        let mut e = Engine::new();
        e.set_base_library(lib.clone());
        call(&mut e, "project_new", json!({ "title": "thermo-wg", "dim": 2, "h": 0.12e-6 }));
        call(&mut e, "add_rect", json!({ "name": "clad", "min": [-1.2e-6, -0.8e-6], "max": [1.2e-6, 0.8e-6] }));
        call(&mut e, "add_rect", json!({ "name": "core", "min": [-0.25e-6, -0.11e-6], "max": [0.25e-6, 0.11e-6] }));
        call(
            &mut e,
            "add_overlay",
            json!({
                "regions": [
                    { "name": "clad", "input": "clad" },
                    { "name": "core", "input": "core" }
                ]
            }),
        );
        call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
        call(&mut e, "set_material", json!({ "physics": "dfs", "region": "core", "material": "thermo_si" }));
        call(&mut e, "set_material", json!({ "physics": "dfs", "region": "clad", "material": "thermo_sio2" }));
        call(
            &mut e,
            "add_condition",
            json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": temp_k } }),
        );

        let freq = 299_792_458.0 / 1.55e-6;
        call(
            &mut e,
            "add_physics",
            json!({
                "physics": "ems",
                "study": "modes",
                "order": 1,
                "study_params": { "freq": freq, "n_target": 2.4, "n_modes": 1 }
            }),
        );
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "core", "material": "thermo_si" }));
        call(&mut e, "set_material", json!({ "physics": "ems", "region": "clad", "material": "thermo_sio2" }));
        call(&mut e, "add_condition", json!({ "physics": "ems", "on": "outer", "kind": "pec" }));
        e
    };

    // Resolving dfs + ems together must not trigger a false dependency cycle.
    let mut e = build_waveguide(320.0);
    let chk = call(&mut e, "check_project", json!({}));
    assert_eq!(chk["ok"], json!(true));

    // Solving ems before dfs warns about missing upstream result and omits upstream_used.
    let cold_ems = call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
    assert!(cold_ems.get("upstream_used").is_none(), "unexpected upstream_used: {cold_ems}");
    let warns = cold_ems["warnings"].as_array().expect("missing-upstream warning");
    assert!(
        warns.iter().any(|w| w.as_str().is_some_and(|s| s.contains("dfs"))),
        "expected missing dfs warning, got {warns:?}"
    );

    // Solving dfs then ems sequentially transfers T and reports upstream_used: ["dfs"].
    call(&mut e, "solve_run", json!({ "physics": "dfs", "wait": true }));
    let seeded_ems = call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
    assert_eq!(seeded_ems["upstream_used"], json!(["dfs"]));
    assert!(seeded_ems.get("warnings").is_none(), "unexpected warnings: {seeded_ems}");

    let to_rep = call(&mut e, "analyse", json!({ "analysis": "thermo_optic", "physics": "ems" }));
    assert!(
        (to_rep["wavelength_m"].as_f64().unwrap() - 1.55e-6).abs() < 1e-12,
        "unexpected wavelength_m in thermo_optic: {to_rep}"
    );
    let dn_eff_dt = to_rep["dn_eff_dT_per_k"].as_f64().expect("dn_eff_dT_per_k");
    assert!(dn_eff_dt.is_finite() && dn_eff_dt > 0.0, "expected positive dn_eff_dT, got {dn_eff_dt}");
    assert!(to_rep["delta_n_eff"].as_f64().is_some_and(f64::is_finite));

    // Compare against finite-difference n_eff between T=300 K and T=320 K.
    let mut e300 = build_waveguide(300.0);
    call(&mut e300, "solve_run", json!({ "physics": "dfs", "wait": true }));
    call(&mut e300, "solve_run", json!({ "physics": "ems", "wait": true }));
    let info300 = call(&mut e300, "result_info", json!({ "physics": "ems" }));
    let info320 = call(&mut e, "result_info", json!({ "physics": "ems" }));
    let eig0 = |info: &serde_json::Value| -> f64 {
        info[0]["solutions"][0]["eigenvalue"][0]
            .as_f64()
            .or_else(|| info[0]["solutions"][0]["value"].as_f64())
            .expect("mode n_eff")
    };
    let n300 = eig0(&info300);
    let n320 = eig0(&info320);
    let fd_dn_dt = (n320 - n300) / 20.0;
    assert!(fd_dn_dt > 0.0, "higher T must raise effective index via positive dn/dT: {n300} -> {n320}");
    let rel_diff = (dn_eff_dt - fd_dn_dt).abs() / fd_dn_dt.abs().max(1e-12);
    assert!(rel_diff < 0.25, "perturbation dn_eff/dT ({dn_eff_dt:.3e}) should agree with finite diff ({fd_dn_dt:.3e})");

    let mv = call(&mut e, "analyse", json!({ "analysis": "mode_volume", "physics": "ems" }));
    let a_eff = mv["a_eff_m2"].as_f64().expect("a_eff_m2");
    assert!(a_eff.is_finite() && a_eff > 0.0, "expected positive a_eff_m2, got {a_eff}");
    assert!(mv["localisation_fraction"].as_f64().is_some_and(f64::is_finite));
    let core_loc = mv["confinement_by_domain"]["core"].as_f64().expect("core confinement");
    assert!(core_loc > 0.0 && core_loc <= 1.0, "unexpected core confinement: {core_loc}");

    let _ = std::fs::remove_dir_all(&lib_dir);
}

#[test]
fn p6_optomechanics_scan_modes_and_one_based_error() {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "optomech-scan", "dim": 2, "h": 0.16e-6 }));
    call(&mut e, "add_rect", json!({ "name": "core", "min": [0.0, 0.0], "max": [0.8e-6, 0.4e-6] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "core", "input": "core" }] }));

    let freq = 299_792_458.0 / 1.55e-6;
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "modes",
            "order": 1,
            "study_params": { "freq": freq, "n_target": 3.0, "n_modes": 1 }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "core", "material": "silicon" }));
    call(&mut e, "add_condition", json!({ "physics": "ems", "on": "outer", "kind": "pec" }));

    // Unclamped free-free 2D beam produces rigid-body zero modes + elastic modes.
    call(
        &mut e,
        "add_physics",
        json!({ "physics": "sms", "study": "eigenfrequency", "order": 1, "study_params": { "n_modes": 6, "f_search": 1.0e8 } }),
    );
    call(&mut e, "set_material", json!({ "physics": "sms", "region": "core", "material": "silicon" }));

    call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));
    call(&mut e, "solve_run", json!({ "physics": "sms", "wait": true }));

    let bad = e
        .call(
            "analyse",
            &json!({
                "analysis": "optomechanics",
                "physics": "sms",
                "params": { "optical_physics": "ems", "optical_mode": 0 }
            }),
        )
        .unwrap_err()
        .to_string();
    assert!(bad.contains("optical_mode_index"), "expected optical_mode_index hint, got: {bad}");

    let scan = call(
        &mut e,
        "analyse",
        json!({
            "analysis": "optomechanics",
            "physics": "sms",
            "params": { "optical_physics": "ems", "optical_mode": 1, "scan_modes": true }
        }),
    );
    assert!(
        scan["rigid_body_modes_skipped"].as_u64().is_some_and(|n| n >= 1),
        "expected skipped rigid body modes: {scan}"
    );
    assert!(scan["modes"].as_array().is_some_and(|m| !m.is_empty()), "expected non-empty scanned modes: {scan}");
}

#[test]
fn p6_eager_conditions_set_condition_and_pml_proximity_warning() {
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "cond-pml", "dim": 2, "h": 0.3e-6 }));
    call(&mut e, "add_rect", json!({ "name": "domain", "min": [-2.0e-6, -1.0e-6], "max": [2.0e-6, 1.0e-6] }));
    call(&mut e, "add_rect", json!({ "name": "core", "min": [0.9e-6, -0.25e-6], "max": [1.3e-6, 0.25e-6] }));
    call(&mut e, "add_rect", json!({ "name": "pml_r", "min": [1.5e-6, -1.0e-6], "max": [2.0e-6, 1.0e-6] }));
    call(
        &mut e,
        "add_overlay",
        json!({
            "regions": [
                { "name": "clad", "input": "domain" },
                { "name": "core", "input": "core" },
                { "name": "pml_r", "input": "pml_r" }
            ]
        }),
    );

    let freq = 299_792_458.0 / 1.55e-6;
    call(
        &mut e,
        "add_physics",
        json!({ "physics": "ems", "study": "modes", "order": 1, "study_params": { "freq": freq, "n_target": 2.4, "n_modes": 1 } }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "core", "material": { "eps_r": 12.0 } }));
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 1.0 } }));
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "pml_r", "material": { "eps_r": 1.0 } }));
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "pml_r", "kind": "pml", "params": { "x": "plus", "y": "off", "z": "off", "coord": "cartesian" } }),
    );

    let bad_kind =
        e.call("add_condition", &json!({ "physics": "ems", "on": "outer", "kind": "pecc" })).unwrap_err().to_string();
    assert!(bad_kind.contains("did you mean"), "expected kind typo suggestion: {bad_kind}");
    let bad_on = e
        .call(
            "add_condition",
            &json!({ "physics": "ems", "on": "coree", "kind": "pml", "params": { "x": "plus", "y": "off", "z": "off", "coord": "cartesian" } }),
        )
        .unwrap_err()
        .to_string();
    assert!(bad_on.contains("did you mean"), "expected target typo suggestion: {bad_on}");

    // Core sits 0.2 um from pml_r (< 0.8 * 1.55 um = 1.24 um) -> warning emitted.
    let chk_close = call(&mut e, "check_project", json!({}));
    let warns = chk_close["warnings"].as_array().expect("warnings array");
    assert!(
        warns
            .iter()
            .any(|w| w.as_str().is_some_and(|s| s.contains("PML proximity warning") && s.contains("0.8 * lambda_0"))),
        "expected PML proximity warning, got {warns:?}"
    );

    // Move core >= 1.5 um from pml_r -> warning disappears.
    let mut e_far = Engine::new();
    call(&mut e_far, "project_new", json!({ "title": "cond-pml-far", "dim": 2, "h": 0.3e-6 }));
    call(&mut e_far, "add_rect", json!({ "name": "domain", "min": [-2.0e-6, -1.0e-6], "max": [2.0e-6, 1.0e-6] }));
    call(&mut e_far, "add_rect", json!({ "name": "core", "min": [-0.6e-6, -0.25e-6], "max": [-0.1e-6, 0.25e-6] }));
    call(&mut e_far, "add_rect", json!({ "name": "pml_r", "min": [1.5e-6, -1.0e-6], "max": [2.0e-6, 1.0e-6] }));
    call(
        &mut e_far,
        "add_overlay",
        json!({
            "regions": [
                { "name": "clad", "input": "domain" },
                { "name": "core", "input": "core" },
                { "name": "pml_r", "input": "pml_r" }
            ]
        }),
    );
    call(
        &mut e_far,
        "add_physics",
        json!({ "physics": "ems", "study": "modes", "order": 1, "study_params": { "freq": freq, "n_target": 2.4, "n_modes": 1 } }),
    );
    call(&mut e_far, "set_material", json!({ "physics": "ems", "region": "core", "material": { "eps_r": 12.0 } }));
    call(&mut e_far, "set_material", json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 1.0 } }));
    call(&mut e_far, "set_material", json!({ "physics": "ems", "region": "pml_r", "material": { "eps_r": 1.0 } }));
    call(
        &mut e_far,
        "add_condition",
        json!({ "physics": "ems", "on": "pml_r", "kind": "pml", "params": { "x": "plus", "y": "off", "z": "off", "coord": "cartesian" } }),
    );
    let chk_far = call(&mut e_far, "check_project", json!({}));
    assert_eq!(chk_far["warnings"].as_array().map(Vec::len), Some(0));

    // Preserve engine.rs:463-467 and test set_condition upsert by (kind, on) and index.
    call(&mut e, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
    let ins = call(
        &mut e,
        "set_condition",
        json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 300.0 } }),
    );
    assert_eq!(ins["index"], json!(0));
    assert_eq!(ins["replaced"], json!(false));
    let upd_same = call(
        &mut e,
        "set_condition",
        json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 310.0 } }),
    );
    assert_eq!(upd_same["index"], json!(0));
    assert_eq!(upd_same["replaced"], json!(true));
    let upd_idx = call(
        &mut e,
        "set_condition",
        json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "index": 0, "params": { "value": 320.0 } }),
    );
    assert_eq!(upd_idx["index"], json!(0));
    assert_eq!(upd_idx["replaced"], json!(true));
    assert_eq!(e.project().spec("dfs").unwrap().bcs.len(), 1);

    // Cross-physics BC kind accepted eagerly (`engine.rs:463-467` contract) and rejected at solve time.
    let mut e_dfs = Engine::new();
    call(&mut e_dfs, "project_new", json!({ "title": "dfs-ground", "dim": 2, "h": 0.2 }));
    call(&mut e_dfs, "add_rect", json!({ "name": "body", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
    call(&mut e_dfs, "add_overlay", json!({ "regions": [{ "name": "body", "input": "body" }] }));
    call(&mut e_dfs, "add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
    call(&mut e_dfs, "set_material", json!({ "physics": "dfs", "region": "body", "material": "silicon" }));
    call(&mut e_dfs, "add_condition", json!({ "physics": "dfs", "on": "outer", "kind": "ground" }));
    let solve_err = e_dfs.call("solve_run", &json!({ "physics": "dfs", "wait": true })).unwrap_err().to_string();
    assert!(
        solve_err.contains("not a heat-transfer boundary condition"),
        "expected heat-transfer solve rejection, got: {solve_err}"
    );
}

#[test]
fn p6_geometry_names_sweep_ends_periodic_expr_and_add_lattice() {
    assert_eq!(nyx_engine::geomdesc::all().len(), 37, "geom::Op descriptor count must stay 37");

    // 3D swept unit cell with symbolic phase "kx * a" and hexagonal lattice macro.
    let mut e = Engine::new();
    call(&mut e, "project_new", json!({ "title": "bloch-expr", "dim": 3, "h": 0.16e-6 }));
    call(&mut e, "set_param", json!({ "name": "a", "value": 0.4e-6 }));
    call(&mut e, "set_param", json!({ "name": "kx", "value": 0.0 }));
    call(&mut e, "add_box", json!({ "name": "cell", "min": [0.0, 0.0, 0.0], "max": [0.4e-6, 0.4e-6, 0.2e-6] }));
    call(&mut e, "add_overlay", json!({ "regions": [{ "name": "cell", "input": "cell" }] }));
    call(&mut e, "set_mesh", json!({ "sweep": [{ "thickness": 0.4e-6, "n": 2 }], "sweep_axis": "Y" }));

    let gnames = call(&mut e, "geometry_names", json!({}));
    assert_eq!(gnames["sweep_ends"], json!(["ymin", "ymax"]));
    let bounds = gnames["boundaries"].as_array().unwrap();
    assert!(bounds.iter().any(|b| b == "ymin"));
    assert!(bounds.iter().any(|b| b == "ymax"));

    let freq = 299_792_458.0 / 1.55e-6;
    call(
        &mut e,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "bloch",
            "order": 1,
            "study_params": { "freq": freq, "n_target": 2.0, "n_modes": 1 }
        }),
    );
    call(&mut e, "set_material", json!({ "physics": "ems", "region": "cell", "material": { "eps_r": 4.0 } }));
    call(
        &mut e,
        "add_condition",
        json!({ "physics": "ems", "on": "ymin", "kind": "periodic", "params": { "dest": "ymax", "phase": "kx * a" } }),
    );
    call(&mut e, "check_project", json!({}));
    call(&mut e, "solve_run", json!({ "physics": "ems", "wait": true }));

    let sw = call(
        &mut e,
        "sweep_run",
        json!({
            "name": "kx_band",
            "physics": "ems",
            "reuse": "warm",
            "series": { "cmd": "set_param", "args": { "name": "kx" }, "field": "value", "values": [0.0, 1.0e5] }
        }),
    );
    let sid = sw["sweep"].as_u64().unwrap();
    let tbl = call(&mut e, "sweep_table", json!({ "sweep": sid, "wait_s": 30 }));
    assert_eq!(tbl["complete"], json!(true));
    assert_eq!(tbl["points"].as_array().map(Vec::len), Some(2));
    let pjson = call(&mut e, "project_json", json!({}))["json"].as_str().unwrap().to_string();
    assert!(pjson.contains("kx * a"), "symbolic periodic.phase must be preserved in project JSON");

    // 2D hexagonal lattice macro with omit and shift.
    let mut el = Engine::new();
    call(&mut el, "project_new", json!({ "title": "lattice", "dim": 2, "h": 0.08e-6 }));
    let lat = call(
        &mut el,
        "add_lattice",
        json!({
            "name": "holes",
            "kind": "hexagonal",
            "nx": 3,
            "ny": 2,
            "pitch": 0.4e-6,
            "radius": 0.1e-6,
            "omit": [[1, 1]],
            "shift": [{ "ij": [1, 0], "dx": 0.02e-6, "dy": -0.01e-6 }]
        }),
    );
    assert_eq!(lat["count"].as_u64(), Some(5));
    call(&mut el, "add_overlay", json!({ "regions": [{ "name": "holes", "input": "holes" }] }));
    let ln = call(&mut el, "geometry_names", json!({}));
    assert!(ln["regions"].as_array().unwrap().iter().any(|r| r["name"] == "holes"));
}

#[test]
fn p6_result_info_and_composite_sensitivity_fd_check() {
    // 1. Degenerate square-cube 3D PEC cavity -> time_convention, Q: null, degeneracy_groups, truncation warning.
    let mut ec = Engine::new();
    call(&mut ec, "project_new", json!({ "title": "deg-cavity", "dim": 3, "h": 0.3 }));
    call(&mut ec, "add_box", json!({ "name": "cav", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }));
    call(&mut ec, "add_overlay", json!({ "regions": [{ "name": "cav", "input": "cav" }] }));
    call(
        &mut ec,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "cavity",
            "order": 1,
            "study_params": { "f_search": 0.2e9, "n_modes": 2 }
        }),
    );
    call(&mut ec, "set_material", json!({ "physics": "ems", "region": "cav", "material": { "eps_r": 1.0 } }));
    call(&mut ec, "add_condition", json!({ "physics": "ems", "on": "outer", "kind": "pec" }));
    call(&mut ec, "solve_run", json!({ "physics": "ems", "wait": true }));
    let rinfo = call(&mut ec, "result_info", json!({ "physics": "ems" }));
    assert_eq!(rinfo[0]["time_convention"], json!("exp(+j*omega*t)"));
    assert_eq!(rinfo[0]["solutions"][0]["Q"], Value::Null);
    assert!(
        rinfo[0]["degeneracy_groups"].as_array().is_some_and(|g| !g.is_empty()),
        "square cavity TE10/TE01 pair must form a degeneracy group: {rinfo}"
    );
    assert!(
        rinfo[0]["warnings"]
            .as_array()
            .is_some_and(|ws| ws.iter().any(|w| w.as_str().is_some_and(|s| s.contains("degenerate cluster")))),
        "n_modes=2 ending in degenerate cluster must emit truncation warning: {rinfo}"
    );

    // 2. 2-port 3D driven waveguide -> structured ports with s21_db.
    let mut ep = Engine::new();
    call(&mut ep, "project_new", json!({ "title": "2port", "dim": 3, "h": 0.008 }));
    call(&mut ep, "add_box", json!({ "name": "wg", "min": [0.0, 0.0, 0.0], "max": [0.02286, 0.02, 0.01016] }));
    call(&mut ep, "add_overlay", json!({ "regions": [{ "name": "wg", "input": "wg" }] }));
    call(
        &mut ep,
        "add_physics",
        json!({
            "physics": "ems",
            "study": "driven",
            "order": 1,
            "study_params": { "f_min": 10.5e9, "f_max": 10.5e9, "n_points": 1 }
        }),
    );
    call(&mut ep, "set_material", json!({ "physics": "ems", "region": "wg", "material": { "eps_r": 1.0 } }));
    call(
        &mut ep,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & !(plane(y = 0) | plane(y = 0.02))", "kind": "pec" }),
    );
    call(
        &mut ep,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(y = 0)", "kind": "waveport", "params": { "name": "p_in", "mode": 1 } }),
    );
    call(
        &mut ep,
        "add_condition",
        json!({ "physics": "ems", "on": "outer & plane(y = 0.02)", "kind": "waveport", "params": { "name": "p_out", "mode": 1 } }),
    );
    call(&mut ep, "solve_run", json!({ "physics": "ems", "wait": true }));
    let pinfo = call(&mut ep, "result_info", json!({ "physics": "ems" }));
    assert_eq!(pinfo[0]["ports"]["names"].as_array().map(Vec::len), Some(2));
    assert!(pinfo[0]["ports"]["s21_db"].as_array().is_some_and(|s| !s.is_empty()), "expected s21_db: {pinfo}");

    // 3. Composite sensitivity (weighted_sum & smooth_min) + central fd_check.
    let mut es = Engine::new();
    call(&mut es, "project_new", json!({ "title": "comp-sens", "dim": 2, "h": 0.1e-6 }));
    call(&mut es, "set_param", json!({ "name": "w", "value": 0.44e-6 }));
    call(&mut es, "set_param", json!({ "name": "h_c", "value": 0.22e-6 }));
    call(&mut es, "add_rect", json!({ "name": "clad", "min": [-1.0e-6, -0.8e-6], "max": [1.0e-6, 0.8e-6] }));
    call(&mut es, "add_rect", json!({ "name": "core", "min": ["-w/2", "-h_c/2"], "max": ["w/2", "h_c/2"] }));
    call(
        &mut es,
        "add_overlay",
        json!({ "regions": [{ "name": "clad", "input": "clad" }, { "name": "core", "input": "core" }] }),
    );
    let freq = 299_792_458.0 / 1.55e-6;
    call(
        &mut es,
        "add_physics",
        json!({ "physics": "ems", "study": "modes", "order": 1, "study_params": { "freq": freq, "n_target": 2.4, "n_modes": 1 } }),
    );
    call(&mut es, "set_material", json!({ "physics": "ems", "region": "core", "material": { "eps_r": 12.1 } }));
    call(&mut es, "set_material", json!({ "physics": "ems", "region": "clad", "material": { "eps_r": 2.1 } }));
    call(&mut es, "add_condition", json!({ "physics": "ems", "on": "outer", "kind": "pec" }));

    let params = json!([{ "kind": "param_var", "name": "w" }, { "kind": "param_var", "name": "h_c" }]);
    let wsum = call(
        &mut es,
        "sensitivity_run",
        json!({
            "physics": "ems",
            "objective": {
                "kind": "weighted_sum",
                "terms": [
                    { "weight": 0.7, "objective": { "kind": "effective_index", "mode": 0 } },
                    { "weight": 0.3, "objective": { "kind": "effective_index", "mode": 0, "target": 2.4 } }
                ]
            },
            "params": params,
            "fd_check": true
        }),
    );
    let w_err = wsum["fd_check"]["max_rel_err"].as_f64().expect("weighted_sum fd_check max_rel_err");
    assert!(w_err < 2e-2, "weighted_sum fd_check max_rel_err too high: {w_err}");

    let smin = call(
        &mut es,
        "sensitivity_run",
        json!({
            "physics": "ems",
            "objective": {
                "kind": "smooth_min",
                "alpha": 10.0,
                "terms": [
                    { "kind": "effective_index", "mode": 0 },
                    { "kind": "effective_index", "mode": 0, "target": 2.4 }
                ]
            },
            "params": params,
            "fd_check": true
        }),
    );
    let s_err = smin["fd_check"]["max_rel_err"].as_f64().expect("smooth_min fd_check max_rel_err");
    assert!(s_err < 2e-2, "smooth_min fd_check max_rel_err too high: {s_err}");
}
