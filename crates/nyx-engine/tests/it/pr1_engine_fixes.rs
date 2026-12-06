// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Integration tests for PR 1 Wave 2 `nyx-engine` fixes:
//! - H3-3: `Engine::validated()` returns `ValidationTier::NonConvergent` on `!converged` or `Error` warnings.
//! - O5-2: `solve_spec_with_inputs` backfills empty `result.physics` and `result.study`.
//! - BUG-S3-1 / UX-S3-2 / UX-S5-1 / G2a-7: `MeshReport` warnings preserved across swept/non-swept builds and surfaced in `mesh_build` + `solve_run`.
//! - O5-1: `add_tag` `"name"` / `"tag"` / `"feature_name"` disambiguation and `project_script` Tier-1 replay.
//! - UX-S1-4 / H1-3 / O1-8: `project_new(ephemeral=true)` suppresses `auto_store` workspace folder creation.
//! - UX-S1-6 / UX-S3-3: early `add_condition` selector syntax validation, `Project::check` empty-selector rejection, and swept end-cap whitelist.

use nyx_engine::validated::{Validation, ValidationTier};
use nyx_engine::{Engine, FemcoreMesher};
use nyx_physics::{
    Applies, BcDesc, Ctx, DiagnosticSeverity, DiagnosticWarning, Dims, Error, Field, FieldDesc, FieldLink, Mesh,
    ParamDesc, Physics, ProblemSpec, PropDesc, PropKind, Registry, Scalar, Sizing, Solution, SolveResult,
    SolverDiagnostics, StudyDesc,
};
use serde_json::{json, Value};
use std::sync::Arc;

struct DiagMockPhysics;

impl Physics for DiagMockPhysics {
    fn id(&self) -> &'static str {
        "dmp"
    }
    fn name(&self) -> &'static str {
        "Diagnostics Mock"
    }
    fn studies(&self) -> Vec<StudyDesc> {
        vec![StudyDesc {
            kind: "mock_study".into(),
            name: "Mock Study".into(),
            doc: "".into(),
            dims: Dims::Both,
            params: vec![ParamDesc::text("mode", "Mode", "ok | nonconv | errwarn | warnonly | empty_meta", "ok")],
        }]
    }
    fn bc_kinds(&self) -> Vec<BcDesc> {
        vec![BcDesc {
            kind: "fix".into(),
            name: "Fix".into(),
            doc: "".into(),
            applies: Applies::Boundary,
            params: vec![],
        }]
    }
    fn properties(&self) -> Vec<PropDesc> {
        vec![PropDesc::new("k", "k", "1", PropKind::Scalar, &[], Some(1.0))]
    }
    fn params(&self) -> Vec<ParamDesc> {
        vec![]
    }
    fn fields(&self, _study: &str) -> Vec<FieldDesc> {
        vec![FieldDesc::new("u", "1", &[], "")]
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
    fn sizing(&self, _s: &ProblemSpec, _lib: Option<&Arc<femcore::material::Library>>) -> Sizing {
        Sizing::default()
    }
    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, _ctx: &mut Ctx) -> Result<SolveResult, Error> {
        let mode = spec.study.params.get("mode").and_then(Value::as_str).unwrap_or("ok");
        let (physics, study) = if mode == "empty_meta" {
            (String::new(), String::new())
        } else {
            ("dmp".to_string(), spec.study.kind.clone())
        };
        let diagnostics = match mode {
            "nonconv" => Some(SolverDiagnostics {
                solver_kind: "gmres".into(),
                iterations: Some(500),
                max_algebraic_residual: 4.2e-2,
                converged: false,
                warnings: vec![],
                ..Default::default()
            }),
            "errwarn" => Some(SolverDiagnostics {
                solver_kind: "direct".into(),
                iterations: None,
                max_algebraic_residual: 1.0e-14,
                converged: true,
                warnings: vec![DiagnosticWarning {
                    code: "ill_conditioned_matrix".into(),
                    severity: DiagnosticSeverity::Error,
                    message: "estimated condition number exceeds breakdown threshold".into(),
                }],
                ..Default::default()
            }),
            "warnonly" | "ok" | "empty_meta" => Some(SolverDiagnostics {
                solver_kind: "direct".into(),
                iterations: None,
                max_algebraic_residual: 1.0e-14,
                converged: true,
                warnings: if mode == "warnonly" {
                    vec![DiagnosticWarning {
                        code: "mild_aspect_ratio".into(),
                        severity: DiagnosticSeverity::Warning,
                        message: "aspect ratio above 10".into(),
                    }]
                } else {
                    vec![]
                },
                ..Default::default()
            }),
            other => return Err(Error::invalid(format!("unknown mode {other}"))),
        };
        Ok(SolveResult {
            physics,
            study,
            order: spec.order,
            dim: mesh.dim() as u8,
            dofs: mesh.n_cells(),
            seconds: 0.001,
            solutions: vec![Solution {
                label: "0".into(),
                fields: vec![Field::scalar("u", "1", vec![1.0; mesh.n_points()])],
                value: Some(1.0),
                ..Default::default()
            }],
            scalars: vec![("qoi".into(), Scalar::Num(1.0))],
            diagnostics,
            ..Default::default()
        })
    }
}

fn mock_engine() -> Engine {
    let mut r = Registry::new();
    r.register(Arc::new(DiagMockPhysics)).unwrap();
    Engine::with(r, Arc::new(FemcoreMesher))
}

fn build_2d_box(e: &mut Engine) {
    e.call("project_new", &json!({ "title": "Box2D", "dim": 2, "h": 0.5 })).unwrap();
    e.call("add_rect", &json!({ "name": "box", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
    e.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "box" }] })).unwrap();
}

#[test]
fn h3_3_validated_returns_non_convergent_on_unconverged_or_error_warning() {
    // 1. Unconverged algebraic solver -> ValidationTier::NonConvergent
    let mut e = mock_engine();
    build_2d_box(&mut e);
    e.call("add_physics", &json!({ "physics": "dmp", "study": "mock_study", "study_params": { "mode": "nonconv" } }))
        .unwrap();
    e.call("set_material", &json!({ "physics": "dmp", "region": "core", "material": { "k": 1.0 } })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let v = e.validated("dmp");
    assert_eq!(v.state, Validation::Exploratory);
    assert_eq!(v.tier, ValidationTier::NonConvergent);
    assert!(v.reason.contains("non-convergence"), "unexpected reason: {}", v.reason);

    // 2. Converged solver with DiagnosticSeverity::Error warning -> ValidationTier::NonConvergent
    e.call("set_study", &json!({ "physics": "dmp", "kind": "mock_study", "params": { "mode": "errwarn" } })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let v_err = e.validated("dmp");
    assert_eq!(v_err.state, Validation::Exploratory);
    assert_eq!(v_err.tier, ValidationTier::NonConvergent);
    assert!(v_err.reason.contains("ill_conditioned_matrix"), "unexpected reason: {}", v_err.reason);

    // 3. Converged solver with only Warning-severity diagnostic -> normal tier (Exploratory without check/estimator, NOT NonConvergent)
    e.call("set_study", &json!({ "physics": "dmp", "kind": "mock_study", "params": { "mode": "warnonly" } })).unwrap();
    e.call("solve_run", &json!({})).unwrap();
    let v_ok = e.validated("dmp");
    assert_ne!(v_ok.tier, ValidationTier::NonConvergent);
    assert_eq!(v_ok.tier, ValidationTier::Exploratory);
}

#[test]
fn o5_2_solve_backfills_empty_physics_and_study_fields() {
    let mut e = mock_engine();
    build_2d_box(&mut e);
    e.call(
        "add_physics",
        &json!({ "physics": "dmp", "study": "mock_study", "study_params": { "mode": "empty_meta" } }),
    )
    .unwrap();
    e.call("set_material", &json!({ "physics": "dmp", "region": "core", "material": { "k": 1.0 } })).unwrap();
    let solved = e.call("solve_run", &json!({})).unwrap();
    assert_eq!(solved["results"][0]["physics"], "dmp");
    assert_eq!(solved["results"][0]["study"], "mock_study");
    let info = e.call("result_info", &json!({ "physics": "dmp" })).unwrap();
    assert_eq!(info[0]["physics"], "dmp");
    assert_eq!(info[0]["study"], "mock_study");
}

#[test]
fn s3_s5_g2a7_mesh_warnings_surfaced_in_mesh_build_and_solve_run_including_swept() {
    // A. 3D coarse lattice mesh (`geomdrive3`: sphere + thin X-slab) -> volume mismatch & missing boundary warnings
    let mut e = Engine::new();
    e.call("project_new", &json!({ "title": "Thin3D", "dim": 3, "h": 0.45 })).unwrap();
    e.call("add_box", &json!({ "name": "host", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] })).unwrap();
    e.call("add_sphere", &json!({ "name": "bead", "center": [0.25, 0.5, 0.5], "r": 0.12 })).unwrap();
    e.call("add_box", &json!({ "name": "film", "min": [0.711, 0.2, 0.2], "max": [0.713, 0.8, 0.8] })).unwrap();
    e.call(
        "add_overlay",
        &json!({ "regions": [
            { "name": "sub", "input": "host" },
            { "name": "bead", "input": "bead" },
            { "name": "film", "input": "film" }
        ] }),
    )
    .unwrap();
    e.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic" })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "sub", "material": { "eps_r": 4.0 } })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "bead", "material": { "eps_r": 6.0 } })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "film", "material": { "eps_r": 10.0 } })).unwrap();
    e.call("add_condition", &json!({ "physics": "dfs", "on": "plane(x = 0.0)", "kind": "ground" })).unwrap();
    e.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "plane(x = 1.0)", "kind": "potential", "params": { "value": 1.0 } }),
    )
    .unwrap();

    let mb = e.call("mesh_build", &json!({})).unwrap();
    let mb_warns: Vec<&str> =
        mb["warnings"].as_array().expect("top-level warnings array").iter().filter_map(Value::as_str).collect();
    assert!(
        mb_warns.iter().any(|w| w.contains("meshed volume") || w.contains("0 facets")),
        "expected thin-layer mesh warning in mesh_build output, got: {mb_warns:?}"
    );

    let sr = e.call("solve_run", &json!({})).unwrap();
    let diag_warns = sr["results"][0]["diagnostics"]["warnings"].as_array().expect("solve diagnostics warnings");
    assert!(
        diag_warns.iter().any(|w| {
            w["severity"] == "warning"
                && matches!(w["code"].as_str(), Some("mesh_volume_mismatch" | "mesh_missing_boundary"))
        }),
        "expected Warning-severity mesh warning in solve_run diagnostics, got: {diag_warns:?}"
    );
    // And because severity is Warning (not Error), converged solve is NOT marked NonConvergent
    assert_ne!(e.validated("dfs").tier, ValidationTier::NonConvergent);

    // B. Swept 2D build preserves MeshReport and surfaces PML < 5 layer warnings in mesh_build and solve_run
    let mut sw = Engine::new();
    sw.call("project_new", &json!({ "title": "Swept2DPml", "dim": 2, "h": 0.25 })).unwrap();
    sw.call("add_rect", &json!({ "name": "win", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
    sw.call("add_overlay", &json!({ "regions": [{ "name": "air", "input": "win" }] })).unwrap();
    sw.call("add_pml", &json!({ "thickness": 0.25, "layers": 2, "sides": ["XMin"] })).unwrap();
    sw.call("set_mesh", &json!({ "sweep": [{ "thickness": 0.5, "n": 2 }] })).unwrap();
    sw.call("add_physics", &json!({ "physics": "dfs", "study": "heat_stationary" })).unwrap();
    sw.call("set_material", &json!({ "physics": "dfs", "region": "air*", "material": { "k": 1.0 } })).unwrap();
    sw.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 300.0 } }),
    )
    .unwrap();

    let sw_mb = sw.call("mesh_build", &json!({})).unwrap();
    assert!(!sw_mb["mesh"]["report"].is_null(), "swept 2D build must preserve MeshReport");
    assert_eq!(sw_mb["mesh"]["report"]["dim"], 3);
    let sw_warns: Vec<&str> = sw_mb["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
    assert!(
        sw_warns.iter().any(|w| w.contains("absorbing layer uses 2 (< 5)")),
        "swept 2D build must surface PML warning: {sw_warns:?}"
    );
    let sw_sr = sw.call("solve_run", &json!({})).unwrap();
    let sw_diag = sw_sr["results"][0]["diagnostics"]["warnings"].as_array().unwrap();
    assert!(
        sw_diag.iter().any(|w| w["code"] == "mesh_pml_layers" && w["severity"] == "warning"),
        "swept solve_run must surface mesh_pml_layers warning: {sw_diag:?}"
    );

    // C. Under-resolved 3D coplanar sheet gap (`UX-S5-1`) surfaced in mesh_build and solve_run
    let mut sh = Engine::new();
    sh.call("project_new", &json!({ "title": "SheetGap", "dim": 3, "h": 40e-6 })).unwrap();
    sh.call("add_box", &json!({ "name": "box", "min": [0.0, 0.0, -40e-6], "max": [200e-6, 200e-6, 40e-6] })).unwrap();
    sh.call("add_rect", &json!({ "name": "p1", "min": [20e-6, 40e-6], "max": [98e-6, 160e-6] })).unwrap();
    sh.call("add_rect", &json!({ "name": "p2", "min": [102e-6, 40e-6], "max": [180e-6, 160e-6] })).unwrap();
    sh.call("add_sheet", &json!({ "name": "s1", "input": "p1", "z": 0.0 })).unwrap();
    sh.call("add_sheet", &json!({ "name": "s2", "input": "p2", "z": 0.0 })).unwrap();
    sh.call("add_overlay", &json!({ "regions": [{ "name": "vac", "input": "box" }] })).unwrap();
    sh.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic" })).unwrap();
    sh.call("set_material", &json!({ "physics": "dfs", "region": "vac", "material": { "eps_r": 1.0 } })).unwrap();
    sh.call("add_condition", &json!({ "physics": "dfs", "on": "s1", "kind": "potential", "params": { "value": 1.0 } }))
        .unwrap();
    sh.call("add_condition", &json!({ "physics": "dfs", "on": "s2", "kind": "ground" })).unwrap();
    let sh_mb = sh.call("mesh_build", &json!({})).unwrap();
    let sh_warns: Vec<&str> = sh_mb["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
    assert!(
        sh_warns.iter().any(|w| w.contains("narrow coplanar sheet gap")),
        "expected sheet gap warning in mesh_build: {sh_warns:?}"
    );
    let sh_sr = sh.call("solve_run", &json!({})).unwrap();
    let sh_diag = sh_sr["results"][0]["diagnostics"]["warnings"].as_array().unwrap();
    assert!(
        sh_diag.iter().any(|w| w["code"] == "mesh_sheet_gap_underresolved" && w["severity"] == "warning"),
        "expected mesh_sheet_gap_underresolved in solve_run diagnostics: {sh_diag:?}"
    );
}

#[test]
fn o5_1_add_tag_delivers_tag_name_supports_alias_and_replays_cleanly() {
    let mut e = Engine::new();
    build_2d_box(&mut e);

    // 1. `add_tag(name=..., sel=...)` delivers `name` to `Op::Tag` and auto-names feature `tag1`
    let r1 = e.call("add_tag", &json!({ "name": "port_left", "sel": "name(box.left)" })).unwrap();
    assert_eq!(r1["name"], "tag1");
    assert_eq!(r1["tag"], "port_left");

    // 2. `add_tag(tag=..., sel=..., feature_name=...)` alias + explicit feature name override
    let r2 = e
        .call("add_tag", &json!({ "tag": "port_right", "sel": "name(box.right)", "feature_name": "right_port_feat" }))
        .unwrap();
    assert_eq!(r2["name"], "right_port_feat");
    assert_eq!(r2["tag"], "port_right");

    let gnames = e.call("geometry_names", &json!({})).unwrap();
    let groups: Vec<&str> = gnames["groups"].as_array().unwrap().iter().map(|g| g["name"].as_str().unwrap()).collect();
    assert!(groups.contains(&"port_left") && groups.contains(&"port_right"), "{groups:?}");

    // Both tagged boundary names work directly in `add_condition`
    e.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic" })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "core", "material": { "eps_r": 2.0 } })).unwrap();
    let c1 = e.call("add_condition", &json!({ "physics": "dfs", "on": "port_left", "kind": "ground" })).unwrap();
    assert_eq!(c1["matched_boundaries"], 1);
    let c2 = e
        .call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "port_right", "kind": "potential", "params": { "value": 5.0 } }),
        )
        .unwrap();
    assert_eq!(c2["matched_boundaries"], 1);

    // 3. `project_script` exports Tier-1 `commands` form (`nyx.add_tag(...)`) — `scriptout::export` only returns `"commands"`
    //    after replaying the generated command sequence on a fresh scratch `Engine` and verifying project equality!
    let exported = e.call("project_script", &json!({})).unwrap();
    assert_eq!(exported["form"], "commands", "Tag features must export in Tier-1 commands form: {exported}");
    let script = exported["script"].as_str().unwrap();
    assert!(script.contains("nyx.add_tag("), "{script}");
    assert!(script.contains("port_left") && script.contains("port_right"), "{script}");
    assert!(exported["commands"].as_u64().unwrap() >= 6, "{exported}");
}

#[test]
fn ux_s1_4_project_new_ephemeral_suppresses_auto_store_workspace_creation() {
    let ws = std::env::temp_dir().join(format!("nyx-ephemeral-ws-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&ws);
    std::fs::create_dir_all(&ws).unwrap();

    let mut e = Engine::new();
    e.set_workspace(ws.clone(), true);

    // Ephemeral project must NOT create a workflow folder on solve_run
    e.call("project_new", &json!({ "title": "ScratchProbe", "dim": 2, "h": 0.5, "ephemeral": true })).unwrap();
    assert!(e.is_ephemeral());
    e.call("add_rect", &json!({ "name": "box", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
    e.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "box" }] })).unwrap();
    e.call("add_physics", &json!({ "physics": "dfs", "study": "heat_stationary" })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "core", "material": { "k": 10.0 } })).unwrap();
    e.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 300.0 } }),
    )
    .unwrap();
    e.call("solve_run", &json!({})).unwrap();
    assert!(e.call("store_runs", &json!({})).is_err(), "ephemeral project must not bind to store");
    let entries_ephem: Vec<_> = std::fs::read_dir(&ws).unwrap().collect();
    assert!(entries_ephem.is_empty(), "ephemeral solve created workspace folders: {entries_ephem:?}");

    // Subsequent normal project_new (default ephemeral=false) DOES auto-store into the workspace
    e.call("project_new", &json!({ "title": "SavedRun", "dim": 2, "h": 0.5 })).unwrap();
    assert!(!e.is_ephemeral());
    e.call("add_rect", &json!({ "name": "box", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
    e.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "box" }] })).unwrap();
    e.call("add_physics", &json!({ "physics": "dfs", "study": "heat_stationary" })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "core", "material": { "k": 10.0 } })).unwrap();
    e.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 300.0 } }),
    )
    .unwrap();
    e.call("solve_run", &json!({})).unwrap();
    assert_eq!(
        e.call("store_runs", &json!({})).unwrap().as_array().unwrap().len(),
        1,
        "non-ephemeral project should auto-store when workspace is active"
    );
    let entries_saved: Vec<_> = std::fs::read_dir(&ws).unwrap().collect();
    assert!(!entries_saved.is_empty(), "expected workflow folder for non-ephemeral project");

    let _ = std::fs::remove_dir_all(&ws);
}

#[test]
fn ux_s1_6_and_s3_3_selector_validation_and_sweep_cap_whitelist() {
    let mut e = Engine::new();
    build_2d_box(&mut e);
    e.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic" })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "core", "material": { "eps_r": 1.0 } })).unwrap();

    // 1. Empty selector rejected immediately in add_condition
    assert!(e.call("add_condition", &json!({ "physics": "dfs", "on": "  ", "kind": "ground" })).is_err());

    // 2. Malformed selector syntax rejected immediately in add_condition
    assert!(e.call("add_condition", &json!({ "physics": "dfs", "on": "plane(", "kind": "ground" })).is_err());

    // 3. Bare region name rejected in add_condition with boundary(region(...)) hint
    let reg_err =
        e.call("add_condition", &json!({ "physics": "dfs", "on": "core", "kind": "ground" })).unwrap_err().to_string();
    assert!(reg_err.contains("boundary(region(core))"), "expected region hint, got: {reg_err}");

    // 4. Swept end caps (`ymin`/`ymax`, `xmin`/`xmax`, `zmin`/`zmax`) whitelisted when `mesh.sweep.is_some()`
    for (axis, lo, hi) in [("Y", "ymin", "ymax"), ("X", "xmin", "xmax"), ("Z", "zmin", "zmax")] {
        let mut sw = Engine::new();
        build_2d_box(&mut sw);
        sw.call("set_mesh", &json!({ "sweep": [{ "thickness": 1.0, "n": 2 }], "sweep_axis": axis })).unwrap();
        sw.call("add_physics", &json!({ "physics": "dfs", "study": "electrostatic" })).unwrap();
        sw.call("set_material", &json!({ "physics": "dfs", "region": "core", "material": { "eps_r": 1.0 } })).unwrap();
        let r_lo = sw.call("add_condition", &json!({ "physics": "dfs", "on": lo, "kind": "ground" })).unwrap();
        let r_hi = sw
            .call(
                "add_condition",
                &json!({ "physics": "dfs", "on": hi, "kind": "potential", "params": { "value": 1.0 } }),
            )
            .unwrap();
        assert_eq!(r_lo["matched_boundaries"], 1);
        assert_eq!(r_hi["matched_boundaries"], 1);
        // Must pass `check_project` BEFORE `mesh_build`!
        sw.call("check_project", &json!({})).unwrap();
    }

    // 5. `Project::check` rejects empty, whitespace-only, and unknown selectors on deserialized Project
    let mut bad_proj = e.project().clone();
    bad_proj.physics[0].bcs.push(nyx_physics::BcSpec { on: "".into(), kind: "ground".into(), params: Value::Null });
    let err = bad_proj.check(e.registry()).unwrap_err().to_string();
    assert!(err.contains("`on`"), "got: {err}");

    let mut ws_proj = e.project().clone();
    ws_proj.physics[0].bcs.push(nyx_physics::BcSpec { on: "   ".into(), kind: "ground".into(), params: Value::Null });
    let ws_err = ws_proj.check(e.registry()).unwrap_err().to_string();
    assert!(ws_err.contains("`on`"), "got: {ws_err}");

    let mut unkn_proj = e.project().clone();
    unkn_proj.physics[0].bcs.push(nyx_physics::BcSpec {
        on: "nonexistent_boundary".into(),
        kind: "ground".into(),
        params: Value::Null,
    });
    assert!(unkn_proj.check(e.registry()).is_err());
}

#[test]
fn step7_ux_e3_3_g1_1_ax_mech_3_and_5_hints_and_warnings() {
    let mut e = Engine::new();
    e.call("project_new", &json!({ "title": "Step7UX", "dim": 2, "h": 0.2 })).unwrap();
    e.call("add_rect", &json!({ "name": "inner", "min": [0.2, 0.2], "max": [0.8, 0.8] })).unwrap();
    e.call("add_rect", &json!({ "name": "outer_box", "min": [0.0, 0.0], "max": [1.0, 1.0] })).unwrap();
    // [AX-MECH-3]: `outer_box` painted AFTER `inner` leaves `inner` empty (`last wins`) -> surfaces geom_empty_region warning.
    e.call(
        "add_overlay",
        &json!({ "regions": [{ "name": "inner_reg", "input": "inner" }, { "name": "outer_reg", "input": "outer_box" }] }),
    )
    .unwrap();
    e.call("add_physics", &json!({ "physics": "dfs", "study": "heat_stationary" })).unwrap();
    e.call("set_material", &json!({ "physics": "dfs", "region": "outer_reg", "material": { "k": 1.0 } })).unwrap();

    // [G1-1]: 2D selector on `plane(y = 1.0)` explains 2D `(x, z)` cross-section plane in both warning and error.
    let g1_warn = e
        .call(
            "add_condition",
            &json!({ "physics": "dfs", "on": "plane(y = 1.0)", "kind": "temperature", "params": { "value": 300.0 } }),
        )
        .unwrap();
    assert_eq!(g1_warn["matched_boundaries"], 0);
    assert!(
        g1_warn["warning"].as_str().unwrap_or("").contains("(x, z)"),
        "expected 2D (x, z) hint in add_condition warning: {g1_warn}"
    );
    e.call("remove_condition", &json!({ "physics": "dfs", "index": 0 })).unwrap();
    let g1_err = e
        .call(
            "set_condition",
            &json!({ "physics": "dfs", "on": "plane(y = 1.0)", "kind": "temperature", "params": { "value": 300.0 } }),
        )
        .unwrap_err()
        .to_string();
    assert!(
        g1_err.contains("selects no boundary of this model") && g1_err.contains("(x, z)"),
        "expected 2D (x, z) hint in G1-1 error, got: {g1_err}"
    );

    e.call(
        "add_condition",
        &json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 300.0 } }),
    )
    .unwrap();

    let mb = e.call("mesh_build", &json!({})).unwrap();
    let mb_warns: Vec<&str> = mb["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
    assert!(
        mb_warns.iter().any(|w| w.contains("inner_reg") && w.contains("empty")),
        "expected AX-MECH-3 overwritten overlay warning in mesh_build, got: {mb_warns:?}"
    );

    let sr = e.call("solve_run", &json!({})).unwrap();
    let diag_warns = sr["results"][0]["diagnostics"]["warnings"].as_array().unwrap();
    assert!(
        diag_warns.iter().any(|w| w["code"] == "geom_empty_region"),
        "expected geom_empty_region warning in solve diagnostics, got: {diag_warns:?}"
    );

    // [UX-E3-3]: negative integer index reports non-negative integer (>= 0), never misleading "whole number".
    let idx_err =
        e.call("integrate", &json!({ "physics": "dfs", "solution": -1, "expr": "T" })).unwrap_err().to_string();
    assert!(
        idx_err.contains("non-negative integer (>= 0)") && !idx_err.contains("whole number"),
        "unexpected solution=-1 error: {idx_err}"
    );

    // [AX-MECH-5]: per-physics `active_domains` subset with outer selector emits helpful hint on solve failure.
    let mut ax5 = Engine::new();
    ax5.call("project_new", &json!({ "title": "AxMech5", "dim": 2, "h": 0.2 })).unwrap();
    ax5.call("add_rect", &json!({ "name": "air", "min": [0.0, 0.0], "max": [2.0, 2.0] })).unwrap();
    ax5.call("add_rect", &json!({ "name": "core", "min": [0.5, 0.0], "max": [1.5, 1.0] })).unwrap();
    ax5.call(
        "add_overlay",
        &json!({ "regions": [{ "name": "air", "input": "air" }, { "name": "core", "input": "core" }] }),
    )
    .unwrap();
    ax5.call("add_physics", &json!({ "physics": "sms", "study": "static" })).unwrap();
    ax5.call(
        "set_material",
        &json!({ "physics": "sms", "region": "core", "material": { "E": 1.7e11, "nu": 0.28, "rho": 2329.0 } }),
    )
    .unwrap();
    ax5.call("set_mesh", &json!({ "physics": "sms", "active_domains": ["core"] })).unwrap();
    ax5.call("add_condition", &json!({ "physics": "sms", "on": "outer & plane(z = 0.0)", "kind": "fixed" })).unwrap();
    let ax5_err = ax5.call("solve_run", &json!({ "physics": "sms" })).unwrap_err().to_string();
    assert!(
        ax5_err.contains("active_domains") && ax5_err.contains("boundary(region("),
        "expected AX-MECH-5 active_domains hint, got: {ax5_err}"
    );
}
