// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The engine's persistence, through `nyx-store`: a project is the spec of one experiment of a workflow folder, every solve is a run in its
//! run table, and the search card and the run metrics are made here, from the project and the results, because the store does not know what
//! a project or a result looks like (R21, R25). `StoreLink` is the project's binding to a workflow folder.

use crate::project::{Project, QuotaPolicy, StoreFieldsPolicy};
use nyx_physics::{Error, Scalar, SolveResult};
use nyx_store::runs::{self, Artifact, RunRecord, RunStatus};
use nyx_store::workspace::{apply_retention_policy, Workspace};
use nyx_store::{Card, Dim, GeoCard, WorkflowDir};
use std::collections::BTreeMap;
use std::path::Path;

pub fn infer_error_budget_tier(results: &[SolveResult], hint: Option<&str>) -> String {
    if let Some(t) = hint {
        return t.to_string();
    }
    if results.iter().any(|r| r.diagnostics.as_ref().is_some_and(|d| !d.converged)) {
        return "non_convergent".into();
    }
    for r in results {
        if let Some(sp) = r.error_budget.as_ref().and_then(|eb| eb.spatial_discretization.as_ref()) {
            return match sp.method.as_str() {
                "roache_gci_3grid" => "gci_verified".into(),
                m if m.contains("two_grid") => "two_grid_checked".into(),
                m if m.contains("residual") => "residual_checked".into(),
                _ => "exploratory".into(),
            };
        }
    }
    "exploratory".into()
}

pub(crate) fn resolve_store_fields_policy(
    project: &Project,
    explicit: Option<StoreFieldsPolicy>,
    ws_policy: Option<&nyx_store::model::WorkspacePolicy>,
    is_sweep: bool,
    headless_cli: bool,
    targets_or_results_modes: bool,
    save_fields: bool,
) -> StoreFieldsPolicy {
    let base = explicit
        .or(project.output.store_fields)
        .or_else(|| ws_policy.and_then(|p| p.default_store_fields.as_deref()).and_then(StoreFieldsPolicy::parse))
        .unwrap_or({
            if is_sweep || (headless_cli && targets_or_results_modes) {
                StoreFieldsPolicy::None
            } else {
                StoreFieldsPolicy::Fields
            }
        });
    if !save_fields && explicit != Some(StoreFieldsPolicy::Scalars) {
        return StoreFieldsPolicy::None;
    }
    base
}

fn store_err(e: String) -> Error {
    Error::invalid(e)
}

fn human_physics_study(active: &str, study: &str) -> String {
    if active.is_empty() {
        return "No physics".into();
    }
    match (active, study) {
        ("dfs", "electrostatic") => "Electrostatics".into(),
        ("dfs", "heat_stationary") => "Heat transfer (stationary)".into(),
        ("dfs", "heat_transient") => "Heat transfer (transient)".into(),
        ("dfs", "magnetostatic") => "Magnetostatics".into(),
        ("dfs", "conduction") => "Electrical conduction".into(),
        ("dfs", "" | "none") => "Diffusion".into(),
        ("dfs", other) => format!("Diffusion ({other})"),
        ("ems", "modes") => "EM waves (modes)".into(),
        ("ems", "axisymmetric_modes") => "EM waves (axisymmetric modes)".into(),
        ("ems", "cavity") => "EM waves (cavity)".into(),
        ("ems", "bloch") => "EM waves (Bloch modes)".into(),
        ("ems", "driven") => "EM waves (driven)".into(),
        ("ems", "eme") => "EM waves (EME)".into(),
        ("ems", "nonlinear_driven") => "EM waves (nonlinear driven)".into(),
        ("ems", "nonlinear_modes") => "EM waves (nonlinear modes)".into(),
        ("ems", "dgtd") => "EM waves (DGTD)".into(),
        ("ems", "fdtd") => "EM waves (FDTD)".into(),
        ("ems", "" | "none") => "EM waves".into(),
        ("ems", other) => format!("EM waves ({other})"),
        ("sms", "static") => "Solid mechanics (static)".into(),
        ("sms", "eigenfrequency") => "Solid mechanics (eigenfrequency)".into(),
        ("sms", "axisymmetric_eigenfrequency") => "Solid mechanics (axisymmetric)".into(),
        ("sms", "modes") => "Solid mechanics (waveguide modes)".into(),
        ("sms", "driven") => "Solid mechanics (driven)".into(),
        ("sms", "" | "none") => "Solid mechanics".into(),
        ("sms", other) => format!("Solid mechanics ({other})"),
        (other, "" | "none") => other.to_string(),
        (other, st) => format!("{other} ({st})"),
    }
}

/// The search card of a project (`nyx_store::CardFn`): what the dashboard shows and search finds, generated, never typed.
pub fn card_of(v: &serde_json::Value) -> Card {
    let Ok(p) = serde_json::from_value::<Project>(v.clone()) else {
        return Card { summary: "unreadable project".into(), ..Card::default() };
    };
    let regions: Vec<String> = p
        .geometry
        .features
        .iter()
        .filter_map(|f| match &f.op {
            geom::model::Op::Overlay { regions, .. } => {
                Some(regions.iter().map(|r| r.name.clone()).collect::<Vec<_>>())
            }
            _ => None,
        })
        .flatten()
        .collect();
    let active = p.active.clone().or_else(|| p.physics.first().map(|s| s.physics.clone())).unwrap_or_default();
    let spec = p.spec(&active);
    let study = spec.map(|s| s.study.kind.clone()).unwrap_or_else(|| "none".into());
    let wavelength_m = spec.and_then(|s| s.study.params.get("wavelength").and_then(|w| w.as_f64()));
    let mut materials = vec![];
    for s in &p.physics {
        for (region, m) in &s.materials {
            materials.push(match m {
                nyx_physics::MaterialAssign::Named(n) => format!("{region}: {n}"),
                nyx_physics::MaterialAssign::Oriented { material, euler_deg } => {
                    format!("{region}: {material} at {euler_deg:?} deg")
                }
                nyx_physics::MaterialAssign::Override { material, .. } => {
                    format!("{region}: {material} (inline overrides)")
                }
                nyx_physics::MaterialAssign::Props(_) | nyx_physics::MaterialAssign::PropsTensor(_) => {
                    format!("{region}: inline properties")
                }
            });
        }
    }
    let dims: Vec<Dim> = p
        .geometry
        .params
        .iter()
        .filter_map(|q| match q.value {
            geom::expr::Expr::Num(m) => Some(Dim { name: q.name.clone(), of: "parameter".into(), m }),
            _ => None,
        })
        .collect();
    let swept = p.geometry.dim == 2 && p.mesh.sweep.as_ref().is_some_and(|s| !s.is_empty());
    let effective_dim = if swept { 3 } else { p.geometry.dim };
    let mut keywords: Vec<String> = p.physics.iter().map(|s| s.physics.clone()).collect();
    keywords.extend(p.physics.iter().map(|s| s.study.kind.clone()));
    keywords.extend(regions.iter().map(|r| r.to_lowercase()));
    keywords.extend(p.geometry.features.iter().map(|f| crate::geomdesc::kind_of(&f.op).to_lowercase()));
    if swept {
        keywords.push("3d".into());
        keywords.push("swept".into());
    }
    keywords.sort();
    keywords.dedup();
    let dim_text = if swept { "3D (swept)".to_string() } else { format!("{effective_dim}D") };
    let physics_text = human_physics_study(&active, &study);
    let region_text = format!("{} region{}", regions.len(), if regions.len() == 1 { "" } else { "s" });
    let mut parts = vec![dim_text, physics_text, region_text];
    if let Some(w) = wavelength_m {
        parts.push(format!("{:.0} nm", w * 1e9));
    }
    let summary = parts.join(" · ");
    Card {
        physics: active,
        study,
        dim: effective_dim,
        wavelength_m,
        geometry: GeoCard {
            family: "feature list".into(),
            summary: format!("{} features, regions {}", p.geometry.features.len(), regions.join(", ")),
            dims,
        },
        materials,
        keywords,
        summary,
    }
}

/// The numbers of one result that go in the run table: indexed values and eigenvalues for every solution (`value_1`, `eigenvalue_re_1`,
/// `neff_re_1`, ...) alongside mode-1 backwards-compatible keys (`eigenvalue_re`, `eigenvalue_im`, `neff_re`, `neff_im`), the counts, and
/// every numeric scalar the physics reported (name made into `snake_case`). Formatted text scalars are never parsed.
pub fn metrics_of(res: &SolveResult) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    let is_ems_modes = res.physics == "ems" && res.study == "modes";
    for (idx, s) in res.solutions.iter().enumerate() {
        let j = idx + 1;
        if let Some(v) = s.value {
            if v.is_finite() {
                m.insert(format!("value_{j}"), v);
            }
        }
        if let Some([re, im]) = s.eigenvalue {
            if re.is_finite() {
                m.insert(format!("eigenvalue_re_{j}"), re);
                if idx == 0 {
                    m.insert("eigenvalue_re".into(), re);
                }
                if is_ems_modes {
                    m.insert(format!("neff_re_{j}"), re);
                    if idx == 0 {
                        m.insert("neff_re".into(), re);
                    }
                }
            }
            if im.is_finite() {
                m.insert(format!("eigenvalue_im_{j}"), im);
                if idx == 0 {
                    m.insert("eigenvalue_im".into(), im);
                }
                if is_ems_modes {
                    m.insert(format!("neff_im_{j}"), im);
                    if idx == 0 {
                        m.insert("neff_im".into(), im);
                    }
                }
            }
        }
    }
    m.insert("n_solutions".into(), res.solutions.len() as f64);
    m.insert("dofs".into(), res.dofs as f64);
    m.insert("seconds".into(), res.seconds);
    for (name, s) in &res.scalars {
        if let Scalar::Num(x) = s {
            if x.is_finite() {
                let key: String = name
                    .chars()
                    .map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '_' })
                    .collect();
                let key = key.split('_').filter(|s| !s.is_empty()).collect::<Vec<_>>().join("_");
                if !key.is_empty() {
                    m.entry(key).or_insert(*x);
                }
            }
        }
    }
    m
}

/// Extracts bounded text scalars (`len <= 8192`) from `res` for `RunRecord::scalar_texts`.
pub fn scalar_texts_of(res: &SolveResult) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    for (k, v) in &res.scalars {
        if let Scalar::Text(t) = v {
            if t.len() <= 8192 {
                out.insert(k.clone(), t.clone());
            }
        }
    }
    out
}

/// How a run ended.
pub enum RunOutcome<'a> {
    Solved(&'a [SolveResult]),
    Failed(&'a Error),
}

/// The binding of a project to one experiment of a workflow folder.
pub struct StoreLink {
    pub dir: WorkflowDir,
    pub experiment: String,
    /// the script (name, text) the runs recorded now are made by, when a script drives the engine: its text is kept with each run (S4)
    pub script: Option<(String, String)>,
    /// optional material library override used when resolving `material_hashes` and HDF5 `/provenance/materials_json`
    pub library: Option<std::sync::Arc<femcore::material::Library>>,
}

impl StoreLink {
    /// Makes a new workflow folder under `<workspace>/workflows/<slug>` holding `project` as its first experiment.
    pub fn create(workspace: &Path, project: &Project, origin: &str) -> Result<StoreLink, Error> {
        let dir = WorkflowDir::create_with(workspace, None, &project.title, origin, &project.to_json(), card_of)
            .map_err(store_err)?;
        let experiment = dir.wf.experiments[0].id.clone();
        Ok(StoreLink { dir, experiment, script: None, library: None })
    }

    /// Opens an existing workflow at `<workspace>/workflows/<slug(title)>` (committing `project` if changed)
    /// or creates it when absent.
    pub fn open_or_create(workspace: &Path, title: &str, project: &Project, origin: &str) -> Result<StoreLink, Error> {
        let dir = WorkflowDir::open_or_create_with(workspace, title, origin, &project.to_json(), card_of)
            .map_err(store_err)?;
        let experiment = dir.wf.experiments.last().map(|e| e.id.clone()).unwrap_or_else(|| "e1".into());
        Ok(StoreLink { dir, experiment, script: None, library: None })
    }

    /// Reuses an existing deterministic `<workspace>/workflows/<slug>` if unchanged, otherwise creates
    /// a fresh numbered `<slug>` / `<slug>-2` inside `<workspace>/workflows/`.
    pub fn open_or_create_auto(workspace: &Path, project: &Project, origin: &str) -> Result<StoreLink, Error> {
        let dir =
            WorkflowDir::reuse_unchanged_or_create_with(workspace, &project.title, origin, &project.to_json(), card_of)
                .map_err(store_err)?;
        let experiment = dir.wf.experiments.last().map(|e| e.id.clone()).unwrap_or_else(|| "e1".into());
        Ok(StoreLink { dir, experiment, script: None, library: None })
    }

    /// Opens a workflow folder and reads the project of its first experiment (or of `experiment`).
    pub fn open(root: &Path, experiment: Option<&str>) -> Result<(StoreLink, Project), Error> {
        let dir = WorkflowDir::open_with(root, card_of).map_err(store_err)?;
        let experiment = match experiment {
            Some(e) => dir
                .wf
                .experiment(e)
                .map(|e| e.id.clone())
                .ok_or_else(|| Error::invalid(format!("no experiment {e}")))?,
            None => dir
                .wf
                .experiments
                .first()
                .map(|e| e.id.clone())
                .ok_or_else(|| Error::invalid("the workflow has no experiment"))?,
        };
        let text = dir.read_spec(&experiment).map_err(store_err)?;
        let project = Project::from_json(&text)?;
        Ok((StoreLink { dir, experiment, script: None, library: None }, project))
    }

    /// Stores the project when it differs from the saved one; returns the new version number, `None` when nothing changed.
    pub fn commit(&mut self, project: &Project) -> Result<Option<u32>, Error> {
        self.dir.commit_spec(&self.experiment, &project.to_json()).map_err(store_err)
    }

    /// Adds a run to the table: the project as it was solved (frozen), the metrics/text scalars of the results and
    /// any failure/verbose log. Heavy HDF5 output (`blobs/<rid>.h5`) follows `StoreFieldsPolicy` without per-run nested folders or `.xdmf`.
    pub fn record(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<&femcore::mesh::MixedDiscretisation>,
    ) -> Result<RunRecord, Error> {
        self.record_with_options(project, outcome, seconds, log, mesh, true, &[])
    }

    /// `record` with explicit `fields_saved` and optional `post_analyses` results.
    #[allow(clippy::too_many_arguments)]
    pub fn record_with_options(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<&femcore::mesh::MixedDiscretisation>,
        fields_saved: bool,
        post_analyses: &[serde_json::Value],
    ) -> Result<RunRecord, Error> {
        let own_models = BTreeMap::new();
        let own_meshes = BTreeMap::new();
        let policy = project.output.store_fields.unwrap_or(if fields_saved {
            StoreFieldsPolicy::Fields
        } else {
            StoreFieldsPolicy::None
        });
        self.record_frozen_full(
            project,
            outcome,
            seconds,
            log,
            mesh,
            None,
            &own_models,
            &own_meshes,
            None,
            policy,
            fields_saved,
            post_analyses,
            None,
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn record_with_staged_h5(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<&femcore::mesh::MixedDiscretisation>,
        model: Option<&crate::meshing::MeshedModel>,
        own_models: &BTreeMap<String, &crate::meshing::MeshedModel>,
        own_meshes: &BTreeMap<String, &femcore::mesh::MixedDiscretisation>,
        policy: StoreFieldsPolicy,
        save_fields: bool,
        post_analyses: &[serde_json::Value],
        staged_h5: Option<(&Path, bool)>,
        error_budget_tier_hint: Option<&str>,
    ) -> Result<RunRecord, Error> {
        self.commit(project)?;
        self.record_frozen_full(
            project,
            outcome,
            seconds,
            log,
            mesh,
            model,
            own_models,
            own_meshes,
            None,
            policy,
            save_fields,
            post_analyses,
            staged_h5,
            error_budget_tier_hint,
        )
    }

    /// Adds a run for a project that is not the experiment's own (a point of a sweep): the run freezes the project it solved, and the
    /// experiment's project, its versions and its history are left as they are.
    pub fn record_point(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<&femcore::mesh::MixedDiscretisation>,
        reuse: Option<&serde_json::Value>,
    ) -> Result<RunRecord, Error> {
        let own_models = BTreeMap::new();
        let own_meshes = BTreeMap::new();
        let policy = project.output.store_fields.unwrap_or(StoreFieldsPolicy::None);
        self.record_frozen_full(
            project,
            outcome,
            seconds,
            log,
            mesh,
            None,
            &own_models,
            &own_meshes,
            reuse,
            policy,
            true,
            &[],
            None,
            None,
        )
    }

    /// `record_point` with explicit `fields_saved` and optional `post_analyses` results.
    #[allow(clippy::too_many_arguments)]
    pub fn record_point_with_options(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<&femcore::mesh::MixedDiscretisation>,
        reuse: Option<&serde_json::Value>,
        fields_saved: bool,
        post_analyses: &[serde_json::Value],
    ) -> Result<RunRecord, Error> {
        let own_models = BTreeMap::new();
        let own_meshes = BTreeMap::new();
        let policy = project.output.store_fields.unwrap_or(StoreFieldsPolicy::None);
        self.record_frozen_full(
            project,
            outcome,
            seconds,
            log,
            mesh,
            None,
            &own_models,
            &own_meshes,
            reuse,
            policy,
            fields_saved,
            post_analyses,
            None,
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn record_point_with_staged_h5(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<&femcore::mesh::MixedDiscretisation>,
        model: Option<&crate::meshing::MeshedModel>,
        own_models: &BTreeMap<String, &crate::meshing::MeshedModel>,
        own_meshes: &BTreeMap<String, &femcore::mesh::MixedDiscretisation>,
        reuse: Option<&serde_json::Value>,
        policy: StoreFieldsPolicy,
        save_fields: bool,
        post_analyses: &[serde_json::Value],
        staged_h5: Option<(&Path, bool)>,
        error_budget_tier_hint: Option<&str>,
    ) -> Result<RunRecord, Error> {
        self.record_frozen_full(
            project,
            outcome,
            seconds,
            log,
            mesh,
            model,
            own_models,
            own_meshes,
            reuse,
            policy,
            save_fields,
            post_analyses,
            staged_h5,
            error_budget_tier_hint,
        )
    }

    fn workspace_root_dir(&self) -> Option<std::path::PathBuf> {
        let p = self.dir.root.parent()?;
        if p.file_name().is_some_and(|n| n == "workflows") {
            p.parent().map(Path::to_path_buf)
        } else {
            Some(self.dir.root.clone())
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn record_frozen_full(
        &mut self,
        project: &Project,
        outcome: RunOutcome,
        seconds: f64,
        log: &[String],
        mesh: Option<&femcore::mesh::MixedDiscretisation>,
        model: Option<&crate::meshing::MeshedModel>,
        own_models: &BTreeMap<String, &crate::meshing::MeshedModel>,
        own_meshes: &BTreeMap<String, &femcore::mesh::MixedDiscretisation>,
        reuse: Option<&serde_json::Value>,
        mut policy: StoreFieldsPolicy,
        save_fields: bool,
        post_analyses: &[serde_json::Value],
        staged_h5: Option<(&Path, bool)>,
        error_budget_tier_hint: Option<&str>,
    ) -> Result<RunRecord, Error> {
        let (existing, _) = self.dir.runs_all();
        let id = runs::next_id(&existing);
        let created_utc = nyx_store::util::iso(nyx_store::util::now_secs());
        let materials_prov = crate::provenance::resolve_materials_for_project(project, self.library.as_deref());
        let material_hashes: BTreeMap<String, String> =
            materials_prov.iter().map(|(k, v)| (k.clone(), v.blake3.clone())).collect();
        let active_physics = project.active.as_deref().or_else(|| project.physics.first().map(|s| s.physics.as_str()));
        let mut rec = RunRecord {
            id: id.clone(),
            t: created_utc.clone(),
            sec: seconds,
            femcore: format!("nyx-engine {}", env!("CARGO_PKG_VERSION")),
            reuse: reuse.cloned(),
            build: Some(crate::provenance::build_provenance()),
            runtime: Some(crate::provenance::runtime_provenance(created_utc)),
            material_hashes: (!material_hashes.is_empty()).then_some(material_hashes),
            physics: active_physics.map(str::to_string),
            study: active_physics.and_then(|code| project.spec(code)).map(|s| s.study.kind.clone()),
            mesh_hash: mesh.map(crate::vvuq_report::canonical_mixed_mesh_blake3),
            mesh_cells: mesh.map(|m| m.n_cells() as u64),
            exp: self.experiment.clone(),
            ..Default::default()
        };
        for p in project.geometry.params.iter().filter_map(|p| match p.value {
            geom::expr::Expr::Num(v) => Some((p.name.clone(), v)),
            _ => None,
        }) {
            rec.params.insert(p.0, p.1);
        }
        let mut log: Vec<String> = log.to_vec();
        let blobs_dir = self.dir.blobs_dir();
        let mut artifacts = vec![];
        #[allow(unused_mut)]
        let mut extra: Vec<Artifact> = vec![];
        let mut write_blob = |path: &Path, kind: &str, rel_path: String, bytes: Vec<u8>| -> Result<(), Error> {
            nyx_store::util::create_private_dir_all(&blobs_dir)
                .map_err(|e| Error::invalid(format!("{}: {e}", blobs_dir.display())))?;
            nyx_store::util::write_atomic(path, &bytes)
                .map_err(|e| Error::invalid(format!("{}: {e}", path.display())))?;
            artifacts.push(Artifact { kind: kind.into(), path: rel_path, bytes: bytes.len() as u64 });
            Ok(())
        };

        let mut ws_policy = None;
        let ws_root_opt = self.workspace_root_dir();
        if let Some(ref ws_root) = ws_root_opt {
            if let Ok(ws) = Workspace::open(ws_root) {
                ws_policy = ws.load_policy().ok().flatten();
            }
        }

        match outcome {
            RunOutcome::Solved(results) => {
                rec.status = RunStatus::Ok;
                rec.diagnostics = crate::provenance::summarize_diagnostics(results);
                if !results.is_empty() {
                    rec.physics = Some(results.iter().map(|r| r.physics.as_str()).collect::<Vec<_>>().join(","));
                    rec.study = Some(results.iter().map(|r| r.study.as_str()).collect::<Vec<_>>().join(","));
                }
                for r in results {
                    let prefix = if results.len() > 1 { format!("{}_", r.physics) } else { String::new() };
                    for (k, v) in metrics_of(r) {
                        rec.metrics.insert(format!("{prefix}{k}"), v);
                    }
                    for (k, t) in scalar_texts_of(r) {
                        rec.scalar_texts.insert(format!("{prefix}{k}"), t);
                    }
                }
                rec.error_budget_tier = Some(infer_error_budget_tier(results, error_budget_tier_hint));

                let has_extensions = results.iter().any(|r| r.extensions.as_ref().is_some_and(|e| !e.is_empty()));
                if !save_fields && policy == StoreFieldsPolicy::Fields {
                    policy = StoreFieldsPolicy::None;
                }
                if policy == StoreFieldsPolicy::None && save_fields && has_extensions {
                    policy = StoreFieldsPolicy::Scalars;
                }

                let max_gb =
                    project.output.max_workspace_gb.or_else(|| ws_policy.as_ref().and_then(|p| p.max_workspace_gb));
                let quota_policy = ws_policy
                    .as_ref()
                    .and_then(|p| p.quota_policy.as_deref().and_then(QuotaPolicy::parse))
                    .filter(|_| project.output.quota_policy.is_default())
                    .unwrap_or(project.output.quota_policy);
                if policy != StoreFieldsPolicy::None {
                    if let (Some(gb), Some(ref ws_root)) = (max_gb, &ws_root_opt) {
                        if let Ok(ws) = Workspace::open(ws_root) {
                            let used = ws.disk_usage_bytes();
                            let limit = (gb * 1_000_000_000.0) as u64;
                            if used >= limit {
                                match quota_policy {
                                    QuotaPolicy::Error => {
                                        return Err(Error::invalid(format!(
                                            "quota_exceeded: workspace usage ({:.3} GB) reached max_workspace_gb ({gb:.3} GB)",
                                            used as f64 / 1e9
                                        )));
                                    }
                                    QuotaPolicy::Downgrade => {
                                        let downgraded = if has_extensions {
                                            StoreFieldsPolicy::Scalars
                                        } else {
                                            StoreFieldsPolicy::None
                                        };
                                        let msg = format!(
                                            "quota_exceeded: workspace usage ({:.3} GB) reached max_workspace_gb ({gb:.3} GB); downgrading store_fields from '{}' to '{}'",
                                            used as f64 / 1e9,
                                            policy.as_str(),
                                            downgraded.as_str()
                                        );
                                        eprintln!("warning: {msg}");
                                        log.push(msg);
                                        policy = downgraded;
                                    }
                                }
                            }
                        }
                    }
                }

                // the fields are never written as JSON text (ADR 62, 63)
                #[cfg(not(feature = "hdf5"))]
                let log_note = (policy != StoreFieldsPolicy::None).then(|| {
                    "the fields are not stored: this build has no HDF5 support (cargo feature `hdf5`)".to_string()
                });
                #[cfg(feature = "hdf5")]
                let log_note: Option<String> = None;
                if let Some(n) = log_note {
                    log.push(n);
                }
                #[cfg(feature = "hdf5")]
                if policy != StoreFieldsPolicy::None {
                    if let Some(mesh) = mesh {
                        nyx_store::util::create_private_dir_all(&blobs_dir)
                            .map_err(|e| Error::invalid(format!("{}: {e}", blobs_dir.display())))?;
                        let path = self.dir.blob_h5(&id);
                        let persist_fields = policy == StoreFieldsPolicy::Fields;
                        let has_mask = project.output.has_persistence_mask();
                        // Guard hard-link/rename strictly on exact policy + staged flags + zero persistence mask.
                        let can_link = staged_h5
                            .filter(|(src, _)| src.is_file())
                            .filter(|(_, staged_fields)| {
                                !has_mask
                                    && ((persist_fields && *staged_fields) || (!persist_fields && !*staged_fields))
                            })
                            .is_some_and(|(src, _)| {
                                std::fs::hard_link(src, &path).or_else(|_| std::fs::rename(src, &path)).is_ok()
                            });
                        if !can_link {
                            let raw_refs: Vec<(String, &SolveResult)> =
                                results.iter().map(|r| (r.physics.clone(), r)).collect();
                            let filtered = if persist_fields && has_mask {
                                crate::h5io::filter_results_for_persistence(
                                    &raw_refs,
                                    project,
                                    model,
                                    own_models,
                                    mesh,
                                    own_meshes,
                                    &project.output,
                                )
                            } else {
                                None
                            };
                            let masked_refs: Vec<(String, &SolveResult)>;
                            let write_refs: &[(String, &SolveResult)] = match &filtered {
                                Some(v) => {
                                    masked_refs = v.iter().map(|(c, r)| (c.clone(), r)).collect();
                                    &masked_refs
                                }
                                None => &raw_refs,
                            };
                            crate::h5io::write_results_mixed(
                                &path,
                                project,
                                mesh,
                                own_meshes,
                                write_refs,
                                crate::h5io::FieldStorageLayout::L4ShuffleDeflatePacked,
                                persist_fields,
                                None,
                                Some(&materials_prov),
                            )
                            .map_err(Error::invalid)?;
                        }
                        extra.push(Artifact {
                            kind: "result".into(),
                            path: format!("blobs/{id}.h5"),
                            bytes: crate::h5io::file_bytes(&path),
                        });
                    }
                }
                #[cfg(not(feature = "hdf5"))]
                let _ = (mesh, model, own_models, own_meshes, staged_h5);
                if !post_analyses.is_empty() {
                    let bytes = serde_json::to_vec(post_analyses).map_err(|e| Error::invalid(e.to_string()))?;
                    let pa_path = self.dir.blob_analyses(&id);
                    write_blob(&pa_path, "analysis", format!("blobs/{id}.analyses.json"), bytes)?;
                }
            }
            RunOutcome::Failed(e) => {
                rec.status = if matches!(e, Error::Cancelled) { RunStatus::Cancelled } else { RunStatus::Failed };
                rec.error = Some(e.to_string());
                let _ = (mesh, model, own_models, own_meshes, staged_h5, policy, save_fields, post_analyses);
            }
        }
        if (rec.status != RunStatus::Ok || project.output.verbose_log) && !log.is_empty() {
            let log_path = self.dir.blob_log(&id);
            write_blob(&log_path, "log", format!("blobs/{id}.log"), format!("{}\n", log.join("\n")).into_bytes())?;
        }
        if let Some((_, text)) = &self.script {
            let (rel_script, _) = self.dir.ensure_script(text).map_err(store_err)?;
            rec.script = Some(rel_script);
        }
        artifacts.extend(extra);
        rec.artifacts = artifacts;
        let spec = project.to_json();
        let saved = self.dir.record_run(&self.experiment, rec, &spec).map_err(store_err)?;

        let keep_last = project.output.keep_fields_last.or_else(|| ws_policy.as_ref().and_then(|p| p.keep_fields_last));
        let keep_best = project.output.keep_fields_best_k.as_ref().map(|(m, k)| (m.as_str(), *k));
        if keep_last.is_some() || keep_best.is_some() {
            apply_retention_policy(&mut self.dir, keep_last, keep_best, None, nyx_store::util::now_secs())
                .map_err(store_err)?;
        }
        Ok(saved)
    }

    /// The run table of the bound experiment, oldest first.
    pub fn runs(&self) -> Vec<RunRecord> {
        self.dir.runs(&self.experiment).0
    }
}

#[cfg(test)]
mod tests {
    use super::card_of;
    use crate::project::{Project, SweepLayer};
    use serde_json::json;

    #[test]
    fn swept_2d_projects_report_effective_3d_card_and_search_keywords() {
        let base = Project::new("Waveguide", 2);
        let plain_val: serde_json::Value = serde_json::from_str(&base.to_json()).unwrap();
        let plain = card_of(&plain_val);
        assert_eq!(plain.dim, 2);
        assert!(plain.summary.starts_with("2D · "), "{}", plain.summary);
        assert!(!plain.keywords.contains(&"swept".to_string()));

        let mut empty_sweep = base.clone();
        empty_sweep.mesh.sweep = Some(vec![]);
        let empty_val: serde_json::Value = serde_json::from_str(&empty_sweep.to_json()).unwrap();
        let empty_card = card_of(&empty_val);
        assert_eq!(empty_card.dim, 2);
        assert!(empty_card.summary.starts_with("2D · "), "{}", empty_card.summary);

        let mut swept = base;
        swept.mesh.sweep =
            Some(vec![SweepLayer { thickness: 2.2e-7, n: 4, domain_offset: 0, fill: None, regions: None }]);
        let swept_val: serde_json::Value = serde_json::from_str(&swept.to_json()).unwrap();
        let card = card_of(&swept_val);
        assert_eq!(card.dim, 3);
        assert!(card.summary.starts_with("3D (swept) · "), "{}", card.summary);
        assert!(card.keywords.contains(&"3d".to_string()));
        assert!(card.keywords.contains(&"swept".to_string()));

        let native_3d = Project::new("Block", 3);
        let native_val = serde_json::to_value(&native_3d).unwrap_or_else(|_| json!({}));
        let native_card = card_of(&native_val);
        assert_eq!(native_card.dim, 3);
        assert!(native_card.summary.starts_with("3D · "), "{}", native_card.summary);
        assert!(!native_card.summary.contains("swept"));
    }

    #[test]
    fn card_of_formats_humanized_physics_and_study_summaries() {
        let mut p_dfs = Project::new("Cap", 2);
        p_dfs.geometry.features.push(geom::model::Feature {
            id: 1,
            name: "regions".into(),
            origin: geom::model::Origin::Code,
            suppressed: false,
            tags: vec![],
            op: geom::model::Op::Overlay {
                regions: vec![
                    geom::model::RegionDef {
                        name: "a".into(),
                        input: 1,
                        kind: geom::model::RegionKind::Material,
                        pinned_id: None,
                    },
                    geom::model::RegionDef {
                        name: "b".into(),
                        input: 2,
                        kind: geom::model::RegionKind::Material,
                        pinned_id: None,
                    },
                ],
                naming: geom::model::NameScheme::Region,
                pins: vec![],
            },
        });
        p_dfs.physics.push(nyx_physics::ProblemSpec {
            format: 1,
            physics: "dfs".into(),
            study: nyx_physics::StudySpec { kind: "electrostatic".into(), params: Default::default() },
            order: 2,
            materials: Default::default(),
            bcs: vec![],
            params: Default::default(),
            ..Default::default()
        });
        let dfs_card = card_of(&serde_json::to_value(&p_dfs).unwrap());
        assert_eq!(dfs_card.summary, "2D · Electrostatics · 2 regions");

        let mut p_ems = Project::new("Cavity", 2);
        p_ems.mesh.sweep =
            Some(vec![SweepLayer { thickness: 1e-6, n: 2, domain_offset: 0, fill: None, regions: None }]);
        p_ems.geometry.features.push(geom::model::Feature {
            id: 1,
            name: "regions".into(),
            origin: geom::model::Origin::Code,
            suppressed: false,
            tags: vec![],
            op: geom::model::Op::Overlay {
                regions: vec![geom::model::RegionDef {
                    name: "core".into(),
                    input: 1,
                    kind: geom::model::RegionKind::Material,
                    pinned_id: None,
                }],
                naming: geom::model::NameScheme::Region,
                pins: vec![],
            },
        });
        p_ems.physics.push(nyx_physics::ProblemSpec {
            format: 1,
            physics: "ems".into(),
            study: nyx_physics::StudySpec { kind: "cavity".into(), params: Default::default() },
            order: 2,
            materials: Default::default(),
            bcs: vec![],
            params: Default::default(),
            ..Default::default()
        });
        let ems_card = card_of(&serde_json::to_value(&p_ems).unwrap());
        assert_eq!(ems_card.summary, "3D (swept) · EM waves (cavity) · 1 region");
    }

    #[test]
    fn record_with_options_records_script_nys_and_xdmf_consistently() {
        let ws = std::env::temp_dir().join(format!("nyx-store-link-art-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&ws);
        std::fs::create_dir_all(&ws).unwrap();

        let mut p = Project::new("ArtTest", 2);
        p.mesh.h = 0.25;
        let (mut link, _) = (super::StoreLink::create(&ws, &p, "ai").unwrap(), ());
        link.script = Some(("demo.nys".into(), "nyx.project_info()".into()));
        let sm = femcore::mesh::SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            vec![0, 1, 2],
            vec![1],
            vec![0, 1, 1, 2, 2, 0],
            vec![1, 1, 1],
        );
        let mesh = femcore::mesh::MixedDiscretisation::from_simplex_mesh(&sm).unwrap();
        let res = nyx_physics::SolveResult {
            physics: "dfs".into(),
            study: "electrostatic".into(),
            order: 1,
            dim: 2,
            dofs: 3,
            seconds: 0.01,
            solutions: vec![nyx_physics::Solution { label: "s0".into(), value: Some(1.0), ..Default::default() }],
            scalars: vec![],
            log: vec!["ok".into()],
            ..Default::default()
        };

        let r_full = link
            .record_with_options(
                &p,
                super::RunOutcome::Solved(std::slice::from_ref(&res)),
                0.01,
                &["log".into()],
                Some(&mesh),
                true,
                &[],
            )
            .unwrap();
        assert_eq!(r_full.script.as_deref().map(|s| s.ends_with(".nys")), Some(true));
        assert!(link.dir.root.join(r_full.script.as_ref().unwrap()).is_file());
        assert_eq!(r_full.physics.as_deref(), Some("dfs"));
        assert_eq!(r_full.study.as_deref(), Some("electrostatic"));
        assert_eq!(r_full.mesh_hash.as_deref(), Some(crate::vvuq_report::canonical_mixed_mesh_blake3(&mesh).as_str()));
        assert_eq!(r_full.mesh_cells, Some(mesh.n_cells() as u64));
        if cfg!(feature = "hdf5") {
            assert!(!r_full.artifacts.iter().any(|a| a.path.ends_with(".xdmf")));
            assert!(r_full.artifacts.iter().any(|a| a.path == format!("blobs/{}.h5", r_full.id)));
        }

        let r_light = link
            .record_with_options(
                &p,
                super::RunOutcome::Solved(std::slice::from_ref(&res)),
                0.01,
                &["log".into()],
                Some(&mesh),
                false,
                &[],
            )
            .unwrap();
        assert_eq!(r_light.script, r_full.script, "script-<b3>.nys is content-addressed and deduplicated");
        assert!(!r_light.artifacts.iter().any(|a| a.path.ends_with(".xdmf")));
        assert!(!r_light.artifacts.iter().any(|a| a.path.ends_with(".h5")));

        let _ = std::fs::remove_dir_all(&ws);
    }

    #[test]
    fn metrics_of_emits_neff_re_alongside_eigenvalue_re_for_ems_modes() {
        let res = nyx_physics::SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            order: 2,
            dim: 2,
            dofs: 100,
            seconds: 0.2,
            solutions: vec![
                nyx_physics::Solution {
                    label: "mode 1".into(),
                    value: Some(10.0),
                    eigenvalue: Some([2.44, 1e-6]),
                    ..Default::default()
                },
                nyx_physics::Solution {
                    label: "mode 2".into(),
                    value: Some(8.5),
                    eigenvalue: Some([2.12, 3e-5]),
                    ..Default::default()
                },
            ],
            ..Default::default()
        };
        let m = super::metrics_of(&res);
        assert_eq!(m.get("eigenvalue_re").copied(), Some(2.44));
        assert_eq!(m.get("eigenvalue_im").copied(), Some(1e-6));
        assert_eq!(m.get("neff_re").copied(), Some(2.44));
        assert_eq!(m.get("neff_im").copied(), Some(1e-6));
        assert_eq!(m.get("eigenvalue_re_1").copied(), Some(2.44));
        assert_eq!(m.get("eigenvalue_re_2").copied(), Some(2.12));
        assert_eq!(m.get("eigenvalue_im_1").copied(), Some(1e-6));
        assert_eq!(m.get("eigenvalue_im_2").copied(), Some(3e-5));
        assert_eq!(m.get("neff_re_1").copied(), Some(2.44));
        assert_eq!(m.get("neff_re_2").copied(), Some(2.12));
        assert_eq!(m.get("neff_im_1").copied(), Some(1e-6));
        assert_eq!(m.get("neff_im_2").copied(), Some(3e-5));
        assert_eq!(m.get("value_1").copied(), Some(10.0));
        assert_eq!(m.get("value_2").copied(), Some(8.5));
    }
}
