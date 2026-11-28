// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The shell around the simulation window: the tab bar (Dashboard, one tab per open workflow, +), the status chip, the search
//! palette entry, and the glue between the window's single live project and the workspace on disk (`nyx-store`).
//!
//! One project lives in memory at a time (`App::proj`, the mesh and the results). Each open workflow tab remembers which of its experiments
//! is loaded; switching tabs or experiments first stores the current spec (`autosave_tick`, `flush`) and then loads the other one from its
//! `experiment.nyx.spec`. Nothing is saved until something changes: a new workflow is a *draft* in memory and gets its folder on the first
//! edit, run, title or note. Every Compute becomes a run record (`record_ok`, `record_end`). Without a workspace (tests, `--batch`) the shell is
//! switched off and the window behaves as before.

use crate::app::App;
use crate::theme;
use eframe::egui::{self, RichText, Vec2};
use nyx_engine::facade::store::runs::{RunPatch, RunRecord, RunStatus};
use nyx_engine::facade::store::util::{hash_bytes, now_secs};
use nyx_engine::facade::store::{Entry, Settings, Workspace, WorkflowDir};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::PathBuf;
use std::time::{Duration, Instant};

#[derive(Clone, Debug, PartialEq)]
pub enum Page {
    Dashboard,
    Workflow(String),
    Settings,
}

/// Where a new workflow starts from: an example (or any project file), or a blank simulation.
pub enum Start {
    Example(PathBuf),
    /// an HDF5 results file: the project it holds with its mesh and results on show (ADR 62, 63)
    Results(PathBuf),
    Blank { physics: String, three_d: bool },
}

/// What fills the centre of the workflow view (ADR 124): the model with its viewport (the tab of the left panel names what is edited or read), the table
/// and plots of the runs, or the comparison of the ticked runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sub {
    Main,
    Runs,
    Compare,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sheet {
    None,
    New,
    Palette,
    Versions,
    Share,
    Open,
    /// the version, the licences of the fonts and the tagline
    About,
}

pub struct OpenWf {
    pub id: String,
    pub dir: Option<WorkflowDir>,
    /// draft state (no folder yet)
    pub draft_title: String,
    pub spec0: String,
    pub draft_spec: String,
    pub tags: Vec<String>,
    pub tag_input: String,
    pub exp: String,
    /// the tab of the left panel: Geometry, Materials, Physics, Study or Results
    pub tab: crate::state::Tab,
    pub sub: Sub,
    pub runs: Vec<RunRecord>,
    pub runs_bad: usize,
    pub filter_text: String,
    pub selected: BTreeSet<String>,
    pub sort: String,
    pub desc: bool,
    pub hidden_cols: BTreeSet<String>,
    pub show_failed: bool,
    pub by_version: bool,
    pub plot_x: String,
    pub plot_y: String,
    pub last_hash: String,
    pub saved_at: Option<Instant>,
    pub notes_open: bool,
    pub notes: String,
    pub function: String,
    pub compare_metric: String,
    pub draft_buf: String,
    pub focus: Option<String>,
    pub sweep: crate::sweepui::Form,
    pub load_error: Option<String>,
    pub nys: crate::sheets::ScriptTabState,
    pub study_params_cache: HashMap<String, HashMap<(String, String), serde_json::Value>>,
}

impl OpenWf {
    pub fn new(id: String) -> OpenWf {
        OpenWf {
            id,
            dir: None,
            draft_title: String::new(),
            spec0: String::new(),
            draft_spec: String::new(),
            tags: vec![],
            tag_input: String::new(),
            exp: "e1".into(),
            tab: crate::state::Tab::Geometry,
            sub: Sub::Main,
            runs: vec![],
            runs_bad: 0,
            filter_text: String::new(),
            selected: BTreeSet::new(),
            sort: "run".into(),
            desc: true,
            hidden_cols: BTreeSet::new(),
            show_failed: false,
            by_version: false,
            plot_x: String::new(),
            plot_y: String::new(),
            last_hash: String::new(),
            saved_at: None,
            notes_open: false,
            notes: String::new(),
            function: "Metric vs parameter".into(),
            compare_metric: String::new(),
            draft_buf: String::new(),
            focus: None,
            sweep: Default::default(),
            load_error: None,
            nys: Default::default(),
            study_params_cache: HashMap::new(),
        }
    }

    pub fn title(&self) -> String {
        match &self.dir {
            Some(d) => d.wf.title.clone(),
            None => if self.draft_title.trim().is_empty() { "New workflow".into() } else { self.draft_title.clone() },
        }
    }

    pub fn reload_runs(&mut self) {
        if let Some(d) = &self.dir {
            let (r, bad) = d.runs(&self.exp);
            self.runs = r;
            self.runs_bad = bad;
            self.selected.retain(|s| self.runs.iter().any(|r| &r.id == s));
        } else {
            self.runs.clear();
        }
    }
}

/// The run that is being solved, so its record can be written whatever the window shows when it ends.
/// The run record whose result is on show: where it lives, and the physics it holds the result of (a convergence verdict is written into it, P6).
#[derive(Clone, Debug)]
pub struct LiveRun {
    pub wf_id: String,
    pub exp: String,
    pub run: String,
    pub physics: String,
}

/// Work that follows a solve and is not needed to show its result, done one piece per frame so that no frame holds more than one piece (the
/// frame that takes a result was 53 to 63 ms: the run record is 9 to 17 ms of file writes and the dashboard refresh 4 to 6 ms; plan P3).
pub enum Deferred {
    /// the run record of a solve that was just taken
    Record { rc: RunCtx, result: std::sync::Arc<nyx_engine::facade::physics::SolveResult> },
    /// the dashboard's list of workflows, after a run was written
    RefreshEntries,
}

pub struct RunCtx {
    pub wf_id: String,
    pub exp: String,
    pub spec_json: String,
    pub params: BTreeMap<String, f64>,
    pub started: Instant,
}

pub struct NewState {
    pub title: String,
    pub template: usize,
    pub physics: String,
    pub three_d: bool,
    pub all_examples: bool,
}

impl Default for NewState {
    fn default() -> Self {
        NewState { title: String::new(), template: 0, physics: "ems".into(), three_d: false, all_examples: false }
    }
}

pub struct Shell {
    pub ws: Option<Workspace>,
    pub entries: Vec<Entry>,
    pub spark: HashMap<String, Vec<f64>>,
    pub page: Page,
    pub tabs: Vec<String>,
    pub open: HashMap<String, OpenWf>,
    /// (workflow id, experiment id) whose spec is in `App::proj`
    pub loaded: Option<(String, String)>,
    pub run: Option<RunCtx>,
    /// the id of the run whose fields are still in `App::results`
    pub live_run: Option<LiveRun>,
    pub sheet: Sheet,
    pub new: NewState,
    pub palette_q: String,
    pub dash_q: String,
    pub dash_physics: String,
    pub dash_status: String,
    pub dash_material: String,
    pub earlier_open: bool,
    pub version_sel: Option<u32>,
    pub version_name: String,
    pub share_level: nyx_engine::facade::store::ShareLevel,
    pub share_only_current: bool,
    pub share_msg: String,
    pub open_file: Option<(PathBuf, nyx_engine::facade::store::archive::Inspection)>,
    pub classic: bool,
    pub dark: bool,
    /// the zoom factor last seen: a change is Ctrl +/- (or the View menu) and is saved
    pub last_zoom: f32,
    /// zoom factor from `set_zoom_factor` waiting for egui's next `begin_pass` before comparison
    pub pending_zoom: Option<f32>,
    /// resolved base UI scale from `NYX_SCALE`, `Settings::scale_mode`, or automatic DPI detection
    pub base_scale: f32,
    /// `--script` `scale <f>` override (never written back to settings)
    pub script_scale: Option<f32>,
    /// physical monitor `(width, height, native_pixels_per_point)` captured at startup or from ViewportInfo
    pub display_phys: Option<(u32, u32, f32)>,
    /// the native menu bar (Windows)
    #[cfg(windows)]
    pub native_menu: Option<crate::menu::Native>,
    pub logo: Option<egui::TextureHandle>,
    pub last_tick: Instant,
    pub last_refresh: Instant,
    pub closed: Vec<String>,
    pub notice: Option<String>,
    /// the "cancel this run?" question is on screen
    pub confirm_cancel: bool,
    /// scripts left out of the file being shared
    pub share_exclude: Vec<String>,
    /// workflow id whose script drawer state currently lives in `App::nys`
    pub nys_owner: Option<String>,
    /// in-place run-results load target `(workflow id, experiment id, run id)`
    pub opening_run: Option<(String, String, String)>,
}

impl Shell {
    /// No workspace: the shell is off (tests and `--batch`).
    pub fn detached() -> Shell {
        Shell {
            ws: None,
            entries: vec![],
            spark: HashMap::new(),
            page: Page::Dashboard,
            tabs: vec![],
            open: HashMap::new(),
            loaded: None,
            run: None,
            live_run: None,
            sheet: Sheet::None,
            new: NewState::default(),
            palette_q: String::new(),
            dash_q: String::new(),
            dash_physics: String::new(),
            dash_status: String::new(),
            dash_material: String::new(),
            earlier_open: true,
            version_sel: None,
            version_name: String::new(),
            share_level: nyx_engine::facade::store::ShareLevel::Recipe,
            share_only_current: false,
            share_msg: String::new(),
            open_file: None,
            classic: true,
            dark: false,
            last_zoom: 1.0,
            pending_zoom: None,
            base_scale: 1.0,
            script_scale: None,
            display_phys: None,
            #[cfg(windows)]
            native_menu: None,
            logo: None,
            last_tick: Instant::now(),
            last_refresh: Instant::now() - Duration::from_secs(60),
            closed: vec![],
            notice: None,
            confirm_cancel: false,
            share_exclude: vec![],
            nys_owner: None,
            opening_run: None,
        }
    }

    pub fn active(&self) -> bool {
        self.ws.is_some() && !self.classic
    }

    pub fn settings(&self) -> Settings {
        self.ws.as_ref().map(|w| w.settings.clone()).unwrap_or_default()
    }

    pub fn current_mut(&mut self) -> Option<&mut OpenWf> {
        match &self.page {
            Page::Workflow(id) => {
                let id = id.clone();
                self.open.get_mut(&id)
            }
            _ => None,
        }
    }
}

/// True when running inside WSL on Linux (WSLg / WSL2).
pub fn is_wsl() -> bool {
    cfg!(target_os = "linux")
        && (std::env::var_os("WSL_DISTRO_NAME").is_some()
            || std::env::var_os("WSL_INTEROP").is_some()
            || std::path::Path::new("/mnt/wslg").exists())
}

/// Optional explicit UI scale override from `NYX_SCALE` (positive finite float clamped to `0.5..=3.0`).
pub fn nyx_scale_env() -> Option<f32> {
    parse_scale_str(&std::env::var("NYX_SCALE").ok()?)
}

fn parse_scale_str(raw: &str) -> Option<f32> {
    let v: f32 = raw.trim().parse().ok()?;
    (v.is_finite() && v > 0.0).then(|| v.clamp(0.5, 3.0))
}

/// Maps `Settings::scale_mode` (`"auto"`, `"100%"`, `"125%"`, `"150%"`, `"175%"`, `"200%"`) to an explicit scale factor.
pub fn parse_scale_mode(mode: &str) -> Option<f32> {
    match mode.trim() {
        "100%" => Some(1.0),
        "125%" => Some(1.25),
        "150%" => Some(1.5),
        "175%" => Some(1.75),
        "200%" => Some(2.0),
        _ => None,
    }
}

/// Computes an automatic UI scale factor when the display reports unscaled pixels (`native_ppp <= 1.15`) on a high-DPI monitor.
pub fn auto_scale_for_display(phys_w: u32, phys_h: u32, native_ppp: f32) -> f32 {
    if !native_ppp.is_finite() || native_ppp > 1.15 {
        return 1.0;
    }
    let long_edge = phys_w.max(phys_h);
    let short_edge = phys_w.min(phys_h);
    if long_edge >= 3200 || short_edge >= 1800 {
        2.0
    } else if long_edge >= 2500 || short_edge >= 1400 {
        1.5
    } else if long_edge >= 2048 {
        1.25
    } else {
        1.0
    }
}

/// Resolves `(base_scale, effective_zoom)` from settings, display metrics, `NYX_SCALE`, and optional `--script scale`.
pub fn resolve_effective_scale(
    scale_mode: &str,
    saved_zoom: f32,
    display_phys: Option<(u32, u32, f32)>,
    env_override: Option<f32>,
    script_override: Option<f32>,
) -> (f32, f32) {
    if let Some(s) = script_override.filter(|v| v.is_finite() && *v > 0.0) {
        let s = s.clamp(0.5, 3.0);
        return (s, s);
    }
    if let Some(s) = env_override.filter(|v| v.is_finite() && *v > 0.0) {
        let s = s.clamp(0.5, 3.0);
        return (s, s);
    }
    let base = parse_scale_mode(scale_mode).unwrap_or_else(|| {
        display_phys.map(|(w, h, p)| auto_scale_for_display(w, h, p)).unwrap_or(1.0)
    });
    let z = if saved_zoom.is_finite() && saved_zoom > 0.0 { saved_zoom.clamp(0.5, 3.0) } else { 1.0 };
    (base, (base * z).clamp(0.5, 3.0))
}

/// Converts a requested logical `[width, height]` and minimum size into clamped winit inner dimensions + maximize hint.
pub fn compute_startup_window_size(
    req_logical: [f32; 2],
    min_logical: [f32; 2],
    scale: f32,
    mon_logical: Option<[f32; 2]>,
) -> ([f32; 2], [f32; 2], bool) {
    let s = if scale.is_finite() && scale > 0.0 { scale.clamp(0.5, 3.0) } else { 1.0 };
    let want_w = (req_logical[0] * s).max(320.0);
    let want_h = (req_logical[1] * s).max(240.0);
    let min_w = (min_logical[0] * s).max(320.0);
    let min_h = (min_logical[1] * s).max(240.0);
    if let Some([mw, mh]) = mon_logical {
        let usable_w = (mw - 16.0).max(400.0);
        let usable_h = (mh - 48.0).max(300.0);
        let exceeds = want_w > usable_w || want_h > usable_h;
        (
            [want_w.clamp(320.0, usable_w), want_h.clamp(240.0, usable_h)],
            [min_w.min(usable_w), min_h.min(usable_h)],
            exceeds,
        )
    } else {
        ([want_w, want_h], [min_w, min_h], false)
    }
}

impl App {
    /// Applies a new zoom factor cleanly without letting `sync_look` treat the asynchronous change as a reset.
    pub fn apply_zoom_factor(&mut self, ctx: &egui::Context, z: f32) {
        let z = z.clamp(0.5, 3.0);
        self.shell.pending_zoom = Some(z);
        self.shell.last_zoom = z;
        ctx.set_zoom_factor(z);
        ctx.request_repaint();
    }

    /// Multiplies the saved user zoom multiplier by `factor`, saves settings, and applies the resulting scale.
    pub fn step_user_zoom(&mut self, ctx: &egui::Context, factor: f32) {
        self.shell.script_scale = None;
        let next = if let Some(ws) = &mut self.shell.ws {
            let updated = (ws.settings.zoom * factor).clamp(0.5, 3.0);
            ws.settings.zoom = updated;
            let _ = ws.save_settings();
            (self.shell.base_scale * updated).clamp(0.5, 3.0)
        } else {
            (ctx.zoom_factor() * factor).clamp(0.5, 3.0)
        };
        self.apply_zoom_factor(ctx, next);
    }

    /// Resets the saved user zoom multiplier back to `1.0` (so `scale_mode` / automatic DPI scaling stays active).
    pub fn reset_user_zoom(&mut self, ctx: &egui::Context) {
        self.shell.script_scale = None;
        let next = if let Some(ws) = &mut self.shell.ws {
            ws.settings.zoom = 1.0;
            let _ = ws.save_settings();
            self.shell.base_scale.clamp(0.5, 3.0)
        } else {
            1.0
        };
        self.apply_zoom_factor(ctx, next);
    }

    /// Switches the shell on with the workspace at `root` (the window passes the default one; `NYX_WORKSPACE` overrides it).
    pub fn attach_workspace(&mut self, root: PathBuf) {
        match Workspace::open(&root) {
            Ok(ws) => {
                let (base, zoom) = resolve_effective_scale(
                    &ws.settings.scale_mode,
                    ws.settings.zoom,
                    self.shell.display_phys,
                    nyx_scale_env(),
                    self.shell.script_scale,
                );
                self.shell.ws = Some(ws);
                self.shell.classic = false;
                self.shell.base_scale = base;
                let ctx = self.ctx.clone();
                self.apply_zoom_factor(&ctx, zoom);
                self.sync_look(&ctx);
                self.refresh_entries();
                let tabs = self.shell.settings().open_tabs;
                for id in tabs {
                    if self.shell.ws.as_ref().and_then(|w| w.find(&id)).is_some() {
                        self.open_tab(&id, false);
                    }
                }
                self.shell.page = Page::Dashboard;
            }
            Err(e) => self.set_error(format!("Workspace {}: {e}; using the classic layout", root.display())),
        }
    }

    pub fn refresh_entries(&mut self) {
        let Some(ws) = &self.shell.ws else { return };
        self.shell.entries = ws.list();
        let mut spark = HashMap::new();
        for e in &self.shell.entries {
            if let Some(x) = e.wf.experiments.last() {
                if x.runs.count > 1 {
                    if let Ok(d) = WorkflowDir::open_with(&e.dir, nyx_engine::store_link::card_of) {
                        spark.insert(e.wf.id.clone(), d.sparkline(&x.id));
                    }
                }
            }
        }
        self.shell.spark = spark;
        self.shell.last_refresh = Instant::now();
    }

    fn save_tabs(&mut self) {
        if let Some(ws) = &mut self.shell.ws {
            ws.settings.open_tabs = self.shell.tabs.iter().filter(|t| self.shell.open.get(*t).is_some_and(|o| o.dir.is_some())).cloned().collect();
            let _ = ws.save_settings();
        }
    }

    // ------------------------------------------------------------------------------------------------------ the live project

    /// The project as it would be saved (the geometry being edited included).
    pub fn spec_json(&self) -> Result<String, String> {
        let mut p = self.engine.project().clone();
        p.geometry = self.geom_edit.clone();
        p.mesh = self.mesh_edit.clone();
        Ok(p.to_json())
    }

    /// Load error on the active workflow tab, if its experiment spec failed to load.
    pub fn active_load_error(&self) -> Option<&str> {
        let Page::Workflow(ref wid) = self.shell.page else { return None };
        self.shell.open.get(wid).and_then(|w| w.load_error.as_deref())
    }

    /// Clears the live model, results, and editing buffers so a failed load never shows a stale workflow's geometry or results.
    pub fn clear_live_model(&mut self) {
        self.shell.loaded = None;
        self.shell.live_run = None;
        self.engine.set_project(nyx_engine::Project::new("", 2));
        self.doc = crate::state::Doc::default();
        self.results.clear();
        self.current = None;
        self.show_results = false;
        self.geom_edit = self.engine.project().geometry.clone();
        self.mesh_edit = self.engine.project().mesh.clone();
        self.geom_ui = Default::default();
        self.feedback.reset();
        self.bc_labels.clear();
        self.domain_names.clear();
        self.rule_errors.clear();
        self.geometry_dirty = false;
        self.picking = None;
        self.picked.clear();
        self.suggestions.clear();
        self.convergence = None;
        self.study_params_cache.clear();
    }

    /// Saves and restores per-workflow `.nys` drawer state across tab/page transitions; hides the drawer outside workflows.
    pub fn sync_nys_on_page_change(&mut self, next_wf: Option<&str>) {
        let prev = self.shell.nys_owner.take();
        if prev.as_deref() == next_wf {
            if next_wf.is_none() && self.nys.open {
                self.nys.open = false;
            }
            return;
        }
        if let Some(prev_id) = prev {
            let snap = self.nys.tab_state();
            if let Some(w) = self.shell.open.get_mut(&prev_id) {
                w.nys = snap;
            }
        }
        if let Some(next_id) = next_wf {
            let restored = self.shell.open.get(next_id).map(|w| w.nys.clone()).unwrap_or_default();
            self.nys.apply_tab_state(restored);
            self.shell.nys_owner = Some(next_id.to_string());
        } else {
            self.nys.apply_tab_state(Default::default());
            self.shell.nys_owner = None;
        }
    }

    pub fn inspector_width_saved(&self) -> Option<f32> {
        self.shell.ws.as_ref().and_then(|ws| ws.settings.inspector_width)
    }

    pub fn save_inspector_width(&mut self, width: Option<f32>) {
        if let Some(ws) = &mut self.shell.ws {
            if ws.settings.inspector_width != width {
                ws.settings.inspector_width = width;
                let _ = ws.save_settings();
            }
        }
    }

    /// Loads stored fields (`results.h5`) for run `rid` of workflow `wid`/`eid` into the open workflow tab.
    pub fn load_run_results(&mut self, wid: &str, eid: &str, rid: &str) {
        if self.refuse_while_busy() {
            return;
        }
        let Some(w) = self.shell.open.get(wid) else { return };
        let Some(d) = &w.dir else { return };
        let exp_dir = d.root.join(eid);
        let run_dir = d.run_dir(eid, rid);
        let mut h5_path = run_dir.join("results.h5");
        if let Some(r) = w.runs.iter().find(|r| r.id == rid) {
            if let Some(art) = r.artifacts.iter().find(|a| a.kind == "result" || a.path.ends_with(".h5")) {
                let p_run = run_dir.join(&art.path);
                let p_exp = exp_dir.join(&art.path);
                if p_exp.exists() {
                    h5_path = p_exp;
                } else if p_run.exists() {
                    h5_path = p_run;
                }
            }
        }
        if !h5_path.exists() {
            self.status = format!("Run {rid} has recorded scalars only — no results.h5 was saved; press Compute to generate fields.");
            return;
        }
        match self.engine.start_open_results(h5_path.to_str().unwrap_or_default()) {
            Ok(job) => {
                self.shell.opening_run = Some((wid.to_string(), eid.to_string(), rid.to_string()));
                self.started(job, crate::app::JobKind::Open, format!("Loading {rid}"), true);
                self.status = format!("Loading stored fields for run {rid}");
            }
            Err(e) => self.set_error(e.to_string()),
        }
    }

    fn physics_and_study_of(spec_json: &str) -> (Option<String>, Option<String>) {
        let Ok(v) = serde_json::from_str::<serde_json::Value>(spec_json) else {
            return (None, None);
        };
        let active = v.get("active").and_then(|a| a.as_str());
        let arr = v.get("physics").and_then(|p| p.as_array());
        let spec = arr.and_then(|list| {
            active
                .and_then(|id| list.iter().find(|s| s.get("physics").and_then(|x| x.as_str()) == Some(id)))
                .or_else(|| list.first())
        });
        let Some(s) = spec else { return (active.map(str::to_string), None) };
        let phys = s.get("physics").and_then(|x| x.as_str()).map(str::to_string);
        let study = s.get("study").and_then(|st| st.get("kind")).and_then(|x| x.as_str()).map(str::to_string);
        (phys, study)
    }

    /// The engine has a new project (opened, or made): the window takes over its geometry and settings and meshes it.
    fn adopt_project(&mut self) {
        self.doc = crate::state::Doc::default();
        self.results.clear();
        self.current = None;
        self.show_results = false;
        self.convergence = None;
        self.study_params_cache.clear();
        self.geom_ui = Default::default();
        self.adopt();
        self.project_path = None;
        self.rebuild_mesh();
        self.tab = crate::state::Tab::Geometry;
    }

    /// Stores the live project in its workflow when it changed (called about once a second, and before anything that replaces it).
    pub fn flush(&mut self) {
        let Some((wid, eid)) = self.shell.loaded.clone() else { return };
        if self.shell.open.get(&wid).is_some_and(|w| w.load_error.is_some()) {
            return;
        }
        let Ok(spec) = self.spec_json() else { return };
        let h = spec_key(&spec);
        let cache_snap = self.study_params_cache.clone();
        let Some(w) = self.shell.open.get_mut(&wid) else { return };
        if !cache_snap.is_empty() || w.study_params_cache.contains_key(&eid) {
            w.study_params_cache.insert(eid.clone(), cache_snap);
        }
        if w.dir.is_none() {
            w.draft_spec = spec.clone();
        }
        if h == w.last_hash {
            return;
        }
        if w.dir.is_none() {
            if spec_key(&spec) == spec_key(&w.spec0) {
                w.last_hash = h;
                return;
            }
            if self.persist_draft(&wid, &spec).is_err() {
                return;
            }
        }
        let Some(w) = self.shell.open.get_mut(&wid) else { return };
        if let Some(d) = &mut w.dir {
            match d.commit_spec(&eid, &spec) {
                Ok(_) => {
                    w.last_hash = h;
                    w.saved_at = Some(Instant::now());
                }
                Err(e) => {
                    let e = format!("Could not save the workflow: {e}");
                    self.set_error(e);
                }
            }
        }
        self.refresh_entries();
    }

    pub fn persist_draft(&mut self, wid: &str, spec: &str) -> Result<(), String> {
        let Some(root) = self.shell.ws.as_ref().map(|w| w.root.clone()) else { return Err("no workspace".into()) };
        let Some(w) = self.shell.open.get_mut(wid) else { return Err("no such workflow".into()) };
        let title = if w.draft_title.trim().is_empty() { "Untitled workflow".to_string() } else { w.draft_title.trim().to_string() };
        // the very first version is the spec the draft started from; this change is then committed on top of it
        let first = if w.spec0.is_empty() { spec.to_string() } else { w.spec0.clone() };
        match WorkflowDir::create_with(&root, Some(wid), &title, "gui", &first, nyx_engine::store_link::card_of) {
            Ok(mut d) => {
                if !w.tags.is_empty() {
                    let _ = d.set_tags(w.tags.clone());
                }
                if !w.notes.is_empty() {
                    let _ = d.set_notes(&w.notes);
                }
                w.last_hash = spec_key(&first);
                w.dir = Some(d);
                self.save_tabs();
                Ok(())
            }
            Err(e) => {
                self.set_error(format!("Could not create the workflow folder: {e}"));
                Err(e)
            }
        }
    }

    /// Loads experiment `eid` of workflow `wid` into the window (the current one is stored first).
    pub fn load_experiment(&mut self, wid: &str, eid: &str) {
        self.flush();
        let Some(w) = self.shell.open.get_mut(wid) else { return };
        w.exp = eid.to_string();
        w.sub = Sub::Main;
        w.reload_runs();
        w.selected.clear();
        let Some(d) = &w.dir else {
            let spec = if !w.draft_spec.is_empty() { w.draft_spec.clone() } else { w.spec0.clone() };
            if spec.is_empty() {
                return;
            }
            match self.engine.call("project_load", &serde_json::json!({ "json": spec })) {
                Ok(_) => {
                    self.adopt_project();
                    let h = spec_key(&spec);
                    let mut restored_cache = HashMap::new();
                    if let Some(w) = self.shell.open.get_mut(wid) {
                        w.last_hash = h;
                        w.load_error = None;
                        restored_cache = w.study_params_cache.get(eid).cloned().unwrap_or_default();
                    }
                    self.study_params_cache = restored_cache;
                    self.shell.loaded = Some((wid.to_string(), eid.to_string()));
                    self.status = "Draft workflow (nothing is saved until you change something).".into();
                }
                Err(e) => {
                    let msg = format!("Draft {wid}: {e}");
                    self.clear_live_model();
                    if let Some(w) = self.shell.open.get_mut(wid) {
                        w.load_error = Some(msg.clone());
                    }
                    self.set_error(msg);
                }
            }
            return;
        };
        let path = d.spec_path(eid);
        match self.engine.call("project_open", &serde_json::json!({ "path": path.to_str().unwrap_or_default() })) {
            Ok(_) => {
                self.adopt_project();
                let h = self.spec_json().map(|x| spec_key(&x)).unwrap_or_default();
                let mut restored_cache = HashMap::new();
                if let Some(w) = self.shell.open.get_mut(wid) {
                    w.last_hash = h;
                    w.load_error = None;
                    w.notes = w.dir.as_ref().map(|d| d.notes()).unwrap_or_default();
                    restored_cache = w.study_params_cache.get(eid).cloned().unwrap_or_default();
                }
                self.study_params_cache = restored_cache;
                self.shell.loaded = Some((wid.to_string(), eid.to_string()));
                self.status = format!("Opened {}", path.display());
            }
            Err(e) => {
                let msg = format!("{}: {e}", path.display());
                self.clear_live_model();
                if let Some(w) = self.shell.open.get_mut(wid) {
                    w.load_error = Some(msg.clone());
                }
                self.set_error(msg);
            }
        }
    }

    /// Opens a tab for the workflow `id` of the workspace and (when `show`) switches to it.
    pub fn open_tab(&mut self, id: &str, show: bool) {
        if !self.shell.open.contains_key(id) {
            let Some(entry) = self.shell.ws.as_ref().and_then(|w| w.find(id)) else { return };
            match WorkflowDir::open_with(&entry.dir, nyx_engine::store_link::card_of) {
                Ok(mut d) => {
                    if d.digest_is_stale() {
                        for eid in d.wf.experiments.iter().map(|e| e.id.clone()).collect::<Vec<_>>() {
                            let _ = d.rebuild_digest(&eid);
                        }
                    }
                    let mut w = OpenWf::new(id.to_string());
                    w.exp = d.wf.experiments.last().map(|e| e.id.clone()).unwrap_or_else(|| "e1".into());
                    w.tags = d.wf.tags.clone();
                    w.dir = Some(d);
                    self.shell.open.insert(id.to_string(), w);
                }
                Err(e) => {
                    self.set_error(e);
                    return;
                }
            }
        }
        if !self.shell.tabs.iter().any(|t| t == id) {
            self.shell.tabs.push(id.to_string());
            self.save_tabs();
        }
        if show {
            self.show_workflow(id);
        }
    }

    pub fn show_workflow(&mut self, id: &str) {
        self.flush();
        self.shell.page = Page::Workflow(id.to_string());
        self.sync_nys_on_page_change(Some(id));
        let eid = self.shell.open.get(id).map(|w| w.exp.clone()).unwrap_or_default();
        if self.shell.loaded.as_ref() != Some(&(id.to_string(), eid.clone())) {
            self.load_experiment(id, &eid);
        }
    }

    /// A new draft workflow from a project (nothing is written until the first change).
    pub fn new_draft(&mut self, title: &str, start: Start) {
        self.flush();
        if let Start::Results(path) = &start {
            // reading the file, meshing its project again and checking the mesh run on a job; the draft workflow is made when it ends (`finish_open`)
            match self.engine.start_open_results(path.to_str().unwrap_or_default()) {
                Ok(job) => {
                    self.opening = Some(title.to_string());
                    self.started(job, crate::app::JobKind::Open, format!("Opening {title}"), true);
                    self.status = format!("Opening {title}: reading the file, meshing its project and checking the mesh");
                }
                Err(e) => self.set_error(e.to_string()),
            }
            return;
        }
        let id = nyx_engine::facade::store::util::short_id();
        let mut w = OpenWf::new(id.clone());
        w.draft_title = title.trim().to_string();
        self.shell.open.insert(id.clone(), w);
        self.shell.tabs.push(id.clone());
        let shown = false;
        match start {
            Start::Example(path) => {
                if self.cmd("project_open", serde_json::json!({ "path": path.to_str().unwrap_or_default() })).is_none() {
                    self.shell.open.remove(&id);
                    self.shell.tabs.retain(|t| t != &id);
                    return;
                }
            }
            Start::Results(_) => {
                self.shell.open.remove(&id);
                self.shell.tabs.retain(|t| t != &id);
                return;
            }
            Start::Blank { physics, three_d } => {
                if let Err(e) = crate::examples::blank(&mut self.engine, &physics, three_d) {
                    self.shell.open.remove(&id);
                    self.shell.tabs.retain(|t| t != &id);
                    self.set_error(e);
                    return;
                }
            }
        }
        if !shown {
            self.adopt_project();
        }
        self.finish_draft(&id, title, shown);
    }

    /// The results file the window was opening on a job is in: its project is the engine's, so the draft workflow is made around it and the
    /// stored results are put on show.
    pub(crate) fn finish_open(&mut self, summary: &serde_json::Value) {
        if let Some((wid, eid, rid)) = self.shell.opening_run.take() {
            self.adopt();
            self.project_path = None;
            self.convergence = None;
            self.study_params_cache.clear();
            self.take_solved(summary);
            let phys = self.current.and_then(|i| self.results.get(i).and_then(|r| r.physics.clone())).unwrap_or_default();
            let next_hash = self.spec_json().map(|x| spec_key(&x)).ok();
            if let Some(w) = self.shell.open.get_mut(&wid) {
                w.sub = Sub::Main;
                w.tab = crate::state::Tab::Results;
                w.load_error = None;
                if let Some(h) = next_hash {
                    w.last_hash = h;
                }
            }
            self.shell.loaded = Some((wid.clone(), eid.clone()));
            self.shell.live_run = Some(LiveRun { wf_id: wid.clone(), exp: eid, run: rid.clone(), physics: phys });
            self.shell.page = Page::Workflow(wid.clone());
            self.sync_nys_on_page_change(Some(&wid));
            self.shell.sheet = Sheet::None;
            self.status = format!("Loaded stored fields for run {rid}");
            return;
        }
        let title = self.opening.take().unwrap_or_else(|| "Results".into());
        let id = nyx_engine::facade::store::util::short_id();
        let mut w = OpenWf::new(id.clone());
        w.draft_title = title.trim().to_string();
        self.shell.open.insert(id.clone(), w);
        self.shell.tabs.push(id.clone());
        self.convergence = None;
        self.study_params_cache.clear();
        self.adopt();
        self.project_path = None;
        self.take_solved(summary);
        self.finish_draft(&id, &title, true);
    }

    /// The end of making a draft workflow: remembers its first spec, makes it the loaded one and shows it.
    fn finish_draft(&mut self, id: &str, title: &str, shown: bool) {
        let id = id.to_string();
        let spec = self.spec_json().unwrap_or_default();
        if let Some(w) = self.shell.open.get_mut(&id) {
            w.spec0 = spec.clone();
            w.draft_spec = spec.clone();
            w.last_hash = spec_key(&spec);
        }
        self.shell.loaded = Some((id.clone(), "e1".into()));
        self.shell.page = Page::Workflow(id.clone());
        self.sync_nys_on_page_change(Some(&id));
        self.shell.sheet = Sheet::None;
        self.status = if shown { format!("Opened {title}: its project, mesh and results. Nothing is saved until you change something.") } else { "New workflow. Nothing is saved until you change something.".into() };
    }

    pub fn close_tab(&mut self, id: &str) {
        if self.shell.run.as_ref().is_some_and(|r| r.wf_id == id) {
            self.shell.notice = Some("This workflow is still computing. Closing its tab does not stop the run; it keeps going and the dashboard card follows it.".into());
        }
        if self.shell.loaded.as_ref().is_some_and(|l| l.0 == id) {
            self.flush();
            self.shell.loaded = None;
        }
        if self.shell.nys_owner.as_deref() == Some(id) {
            self.sync_nys_on_page_change(None);
        }
        self.shell.tabs.retain(|t| t != id);
        if self.shell.run.as_ref().is_none_or(|r| r.wf_id != id) {
            self.shell.open.remove(id);
        }
        if self.shell.page == Page::Workflow(id.to_string()) {
            let next = self.shell.tabs.last().cloned();
            if let Some(t) = next {
                self.show_workflow(&t);
            } else {
                self.shell.page = Page::Dashboard;
                self.shell.loaded = None;
                self.sync_nys_on_page_change(None);
            }
        }
        self.shell.closed.push(id.to_string());
        self.save_tabs();
        self.refresh_entries();
    }

    // ------------------------------------------------------------------------------------------------------ runs

    /// Compute with a run record: stores the spec, remembers what is being solved and starts the solve.
    pub fn shell_compute(&mut self) {
        if !self.shell.active() {
            self.compute();
            return;
        }
        if self.active_load_error().is_some() {
            self.set_error("This workflow failed to load; fix or restore it before computing.");
            return;
        }
        let Page::Workflow(wid) = self.shell.page.clone() else {
            self.status = "Open a workflow to compute.".into();
            return;
        };
        if self.busy.is_some() {
            self.compute();
            return;
        }
        if self.shell.loaded.as_ref().map(|l| &l.0) != Some(&wid) {
            self.show_workflow(&wid);
            if self.active_load_error().is_some() {
                return;
            }
        }
        let Some((_, eid)) = self.shell.loaded.clone() else { return };
        let Ok(spec) = self.spec_json() else { return };
        // a run needs a folder: a draft gets it now (the run is its first change)
        if self.shell.open.get(&wid).is_some_and(|w| w.dir.is_none()) && self.persist_draft(&wid, &spec).is_err() {
            return;
        }
        // a run is tied to the version that holds exactly this spec, which names the physics on show: the store decides whether that is a new version
        if let Some(w) = self.shell.open.get_mut(&wid) {
            w.last_hash.clear();
        }
        self.flush();
        let params = params_of(&spec);
        self.shell.run = Some(RunCtx { wf_id: wid.clone(), exp: eid, spec_json: spec, params, started: Instant::now() });
        self.compute();
        if self.busy.is_none() {
            // refused (nothing to solve on, wrong study): there is no job, so no record
            self.shell.run = None;
        }
    }

    /// A solve finished well: writes its run record (the context `rc` was taken when the solve was taken) and keeps the log with it. Returns the run.
    pub fn record_ok(&mut self, rc: RunCtx, res: &nyx_engine::facade::physics::SolveResult) -> Option<LiveRun> {
        let (wf_id, exp) = (rc.wf_id.clone(), rc.exp.clone());
        let (_, study) = Self::physics_and_study_of(&rc.spec_json);
        let rec = RunRecord {
            sec: res.seconds,
            status: RunStatus::Ok,
            params: rc.params.clone(),
            metrics: crate::spans::span("metrics_of", || nyx_engine::store_link::metrics_of(res)),
            physics: Some(res.physics.clone()),
            study,
            ..Default::default()
        };
        self.write_run(rc, rec, Some(res.log.join("\n")), true).map(|run| LiveRun { wf_id, exp, run, physics: res.physics.clone() })
    }

    /// A convergence check of the result on show has finished: when the engine says the result now rests on a check, the verdict goes into the
    /// run record that solved it (an appended patch line, like a star), so the runs table and a later session know the run was checked.
    pub fn note_check_in_run(&mut self) {
        let Some(live) = self.shell.live_run.clone() else { return };
        let Some(check) = self.engine.validated(&live.physics).check else { return };
        let patch = RunPatch { convergence: Some(check.to_record()), ..Default::default() };
        let Some(w) = self.shell.open.get_mut(&live.wf_id) else { return };
        let Some(d) = w.dir.as_mut() else { return };
        match d.patch_run(&live.exp, &live.run, patch) {
            Ok(()) => {
                if w.exp == live.exp {
                    w.reload_runs();
                }
            }
            Err(e) => self.set_error(format!("Could not record the check in the run: {e}")),
        }
    }

    /// Puts work after a solve in the queue of pieces (a refresh is not queued twice).
    pub fn defer(&mut self, d: Deferred) {
        if matches!(d, Deferred::RefreshEntries) && self.deferred.iter().any(|x| matches!(x, Deferred::RefreshEntries)) {
            return;
        }
        self.deferred.push_back(d);
    }

    /// Does the next piece of work that followed a solve; one piece per call, and `poll` is called once per frame.
    pub fn run_deferred(&mut self) {
        match self.deferred.pop_front() {
            Some(Deferred::Record { rc, result }) => {
                self.shell.live_run = crate::spans::span("record_ok", || self.record_ok(rc, &result));
            }
            Some(Deferred::RefreshEntries) => crate::spans::span("refresh_entries", || self.refresh_entries()),
            None => {}
        }
    }

    /// A solve failed or was cancelled.
    pub fn record_end(&mut self, status: RunStatus, error: Option<String>, job_log: &[String]) {
        let Some(rc) = self.shell.run.take() else { return };
        let (physics, study) = Self::physics_and_study_of(&rc.spec_json);
        let rec = RunRecord {
            sec: rc.started.elapsed().as_secs_f64(),
            status,
            params: rc.params.clone(),
            error,
            physics,
            study,
            ..Default::default()
        };
        let log = (!job_log.is_empty()).then(|| job_log.join("\n"));
        self.write_run(rc, rec, log, false);
    }

    fn write_run(&mut self, rc: RunCtx, mut rec: RunRecord, log: Option<String>, export_h5: bool) -> Option<String> {
        let w = self.shell.open.get_mut(&rc.wf_id)?;
        let rid = {
            let d = w.dir.as_ref()?;
            let (existing, _) = d.runs(&rc.exp);
            if rec.id.is_empty() {
                nyx_engine::facade::store::runs::next_id(&existing)
            } else {
                rec.id.clone()
            }
        };
        rec.id = rid.clone();
        if let Some(ref text) = log {
            rec.artifacts.push(nyx_engine::facade::store::runs::Artifact {
                kind: "log".into(),
                path: format!("runs/{rid}/log.txt"),
                bytes: text.len() as u64,
            });
        }
        if export_h5 {
            #[cfg(feature = "hdf5")]
            rec.artifacts.push(nyx_engine::facade::store::runs::Artifact {
                kind: "result".into(),
                path: format!("runs/{rid}/results.h5"),
                bytes: 0,
            });
        }
        let res = crate::spans::span("record_run", || w.dir.as_mut().map(|d| d.record_run(&rc.exp, rec, &rc.spec_json)))?;
        match res {
            Ok(r) => {
                let d = w.dir.as_mut()?;
                let dir = d.run_dir(&rc.exp, &r.id);
                if let Some(text) = log {
                    let _ = std::fs::create_dir_all(&dir);
                    let _ = std::fs::write(dir.join("log.txt"), text);
                }
                if export_h5 {
                    // written on an engine job, from a snapshot of what the engine holds now: the window does not wait for the file
                    #[cfg(feature = "hdf5")]
                    {
                        let _ = std::fs::create_dir_all(&dir);
                        let target = dir.join("results.h5").to_string_lossy().into_owned();
                        match crate::spans::span("start_export", || self.engine.start_export_results(&target, false)) {
                            Ok(job) => {
                                self.exports.insert(job, target);
                            }
                            Err(e) => self.error = Some(format!("Results file: {e}")),
                        }
                    }
                }
                if let Some(ws) = &self.shell.ws {
                    // housekeeping after each run, by the person's own settings (the defaults delete nothing)
                    let _ = crate::spans::span("housekeeping", || ws.housekeeping(d, now_secs()));
                }
                if w.exp == rc.exp {
                    crate::spans::span("reload_runs", || w.reload_runs());
                }
                w.saved_at = Some(Instant::now());
                self.defer(Deferred::RefreshEntries);
                Some(r.id)
            }
            Err(e) => {
                self.set_error(format!("Could not record the run: {e}"));
                None
            }
        }
    }

    // ------------------------------------------------------------------------------------------------------ frame

    /// The whole window in the shell layout.
    pub fn shell_ui(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        self.sync_look(&ctx);
        #[cfg(windows)]
        {
            let clicked = self.shell.native_menu.as_ref().map(|m| m.take()).unwrap_or_default();
            for act in clicked {
                self.do_act(&ctx, act);
            }
        }
        self.shell_shortcuts(&ctx);
        match self.shell.page.clone() {
            Page::Workflow(ref id) => {
                if self.shell.nys_owner.as_deref() != Some(id.as_str()) {
                    self.sync_nys_on_page_change(Some(id));
                }
            }
            _ => {
                if self.shell.nys_owner.is_some() || self.nys.open {
                    self.sync_nys_on_page_change(None);
                }
            }
        }
        if self.shell.logo.is_none() {
            self.shell.logo = load_logo(&ctx);
        }
        if self.shell.last_refresh.elapsed() > Duration::from_secs(5) && self.shell.page == Page::Dashboard {
            self.refresh_entries();
        }
        egui::Panel::top("tabbar").frame(egui::Frame::new().fill(theme::card(&ctx)).inner_margin(egui::Margin::symmetric(14, 8)).stroke(egui::Stroke::new(1.0, theme::line(&ctx)))).show(ui, |ui| self.top_bar(ui));
        if let Some(err) = self.error.clone() {
            egui::Panel::top("shell_error")
                .frame(egui::Frame::new().fill(theme::card(&ctx)).inner_margin(egui::Margin::symmetric(14, 6)).stroke(egui::Stroke::new(1.0, theme::danger(&ctx))))
                .show(ui, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.label(RichText::new(err).color(theme::danger(&ctx)).strong());
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if ui.small_button("Dismiss").clicked() {
                                self.error = None;
                            }
                        });
                    });
                });
        }
        // the script is a dock on the right, beside the workflow page, not a sheet over it (ADR 124)
        if self.nys.open && matches!(self.shell.page, Page::Workflow(_)) {
            self.script_dock(ui);
        }
        match self.shell.page.clone() {
            Page::Dashboard => self.dashboard_ui(ui),
            Page::Workflow(id) => self.workflow_ui(ui, &id),
            Page::Settings => self.settings_ui(ui),
        }
        self.sheets_ui(&ctx);
        self.nys_confirm_dialog(&ctx);
        self.cancel_dialog(&ctx);
        if let Some(n) = self.shell.notice.clone() {
            egui::Area::new(egui::Id::unique("notice")).order(egui::Order::Tooltip).anchor(egui::Align2::CENTER_BOTTOM, [0.0, -24.0]).show(&ctx, |ui| {
                crate::kit::card(ui, theme::text(&ctx), theme::text(&ctx), 12, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(n).color(theme::page(&ctx)));
                        if ui.button("OK").clicked() {
                            self.shell.notice = None;
                        }
                    });
                });
            });
        }
        if self.shell.last_tick.elapsed() > Duration::from_millis(1200) {
            self.shell.last_tick = Instant::now();
            if !ctx.input(|i| i.pointer.any_down()) && self.shell.run.is_none() {
                self.flush();
            }
        }
        ctx.request_repaint_after(Duration::from_millis(1200));
    }

    fn shell_shortcuts(&mut self, ctx: &egui::Context) {
        let key_cmd = |i: &egui::InputState, key: egui::Key, shift: bool| {
            (i.modifiers.command && i.modifiers.shift == shift && i.key_pressed(key))
                || i.events.iter().any(|e| {
                    matches!(
                        e,
                        egui::Event::Key { key: k, pressed: true, modifiers, .. }
                            if *k == key && modifiers.command && modifiers.shift == shift
                    )
                })
        };
        let (k, n, w, o, tab, shift, t) = ctx.input(|i| (
            key_cmd(i, egui::Key::K, false),
            key_cmd(i, egui::Key::N, false),
            key_cmd(i, egui::Key::W, false),
            key_cmd(i, egui::Key::O, false),
            key_cmd(i, egui::Key::Tab, false) || key_cmd(i, egui::Key::Tab, true),
            i.modifiers.shift
                || i.events.iter().any(|e| matches!(e, egui::Event::Key { pressed: true, modifiers, .. } if modifiers.shift)),
            key_cmd(i, egui::Key::T, true),
        ));
        if k {
            self.shell.sheet = if self.shell.sheet == Sheet::Palette { Sheet::None } else { Sheet::Palette };
            self.shell.palette_q.clear();
        }
        if n {
            self.shell.sheet = Sheet::New;
        }
        if o {
            self.pick_nyx_file();
        }
        if t {
            if let Some(id) = self.shell.closed.pop() {
                self.open_tab(&id, true);
            }
        } else if w {
            if let Page::Workflow(id) = self.shell.page.clone() {
                self.close_tab(&id);
            }
        }
        if tab && !self.shell.tabs.is_empty() {
            let pages: Vec<Page> = std::iter::once(Page::Dashboard).chain(self.shell.tabs.iter().map(|t| Page::Workflow(t.clone()))).collect();
            let i = pages.iter().position(|p| *p == self.shell.page).unwrap_or(0);
            let next = if shift { (i + pages.len() - 1) % pages.len() } else { (i + 1) % pages.len() };
            match pages[next].clone() {
                Page::Workflow(id) => self.show_workflow(&id),
                p => {
                    self.flush();
                    self.shell.page = p;
                    self.sync_nys_on_page_change(None);
                }
            }
        }
    }

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let running_wf = self.shell.run.as_ref().map(|r| r.wf_id.clone());
        let activity = self.activity();
        let busy_visible = !activity.is_idle() || activity.paused || self.show_queue;
        let busy_w = if busy_visible {
            let font = egui::TextStyle::Body.resolve(ui.style());
            let g = ui.painter().layout_no_wrap(activity.chip_text(), font, theme::text(&ctx));
            g.size().x + 56.0
        } else {
            0.0
        };
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 10.0;
            if let Some(tex) = &self.shell.logo {
                // the whole mark, not clipped: it is a square with its own offset shadow, and a rounded clip cut its corners
                ui.add(egui::Image::new(tex).fit_to_exact_size(Vec2::splat(38.0)));
            } else {
                ui.label(RichText::new("Nyx").font(theme::title(24.0)).color(theme::accent(&ctx)));
            }
            let on_dash = self.shell.page == Page::Dashboard;
            let mut go_dash = crate::kit::tab(ui, "dashboard", "Dashboard", on_dash, None, false).select.clicked();
            let mut close = None;
            let mut show = None;
            let gap = ui.spacing().item_spacing.x;
            let font_btn = egui::TextStyle::Button.resolve(ui.style());
            let settings_w = ui.painter().layout_no_wrap("Settings".into(), font_btn, theme::text(&ctx)).size().x + 28.0;
            let avail_after_dash = ui.available_width();
            let search_full = avail_after_dash >= 620.0;
            let search_w = if search_full { 250.0 } else { 150.0 };
            let search_label = if search_full { "Search or run anything        Ctrl K" } else { "Search  Ctrl K" };
            let busy_reserve = if busy_w > 0.0 { busy_w + gap } else { 0.0 };
            let controls_reserve = 34.0 + gap + 34.0 + gap + busy_reserve + search_w + gap + settings_w + 12.0;
            let max_tabs_w = (avail_after_dash - controls_reserve).max(0.0);
            // the workflow tabs that fit (ADR 124): the titles shorten before a tab is dropped, and a tab that does not fit whole is not drawn (the ▾ menu lists them all);
            // nothing scrolls, so no tab is ever half out of view
            let ids: Vec<String> = self.shell.tabs.iter().filter(|i| self.shell.open.contains_key(*i)).cloned().collect();
            let active = ids.iter().position(|i| self.shell.page == Page::Workflow(i.clone()));
            let mut chars = 22;
            let (titles, from, to) = loop {
                let titles: Vec<String> = ids.iter().map(|i| crate::fmt::ellipsize(&self.shell.open[i].title(), chars)).collect();
                let widths: Vec<f32> = titles.iter().map(|t| crate::kit::tab_width(ui, t, true, true)).collect();
                let (from, to) = if max_tabs_w >= 48.0 {
                    fit_window(&widths, gap, max_tabs_w, active)
                } else {
                    (0, 0)
                };
                if (from == 0 && to == ids.len()) || chars <= 16 {
                    break (titles, from, to);
                }
                chars -= 2;
            };
            for id in &ids[from..to] {
                let w = &self.shell.open[id];
                let on = self.shell.page == Page::Workflow(id.clone());
                let title = &titles[ids.iter().position(|i| i == id).unwrap_or(0)];
                let running = running_wf.as_deref() == Some(id.as_str());
                let state = if running {
                    crate::kit::State::Running
                } else if w.load_error.is_some() {
                    crate::kit::State::Failed
                } else if w.dir.is_none() {
                    crate::kit::State::Idle
                } else {
                    crate::kit::State::Done
                };
                let hit = crate::kit::tab(ui, ("tab", id), title, on, Some(state), true);
                hit.select.clone().on_hover_text(format!("{} · {}", w.title(), state.word()));
                if hit.select.clicked() {
                    show = Some(id.clone());
                }
                if hit.select.middle_clicked() {
                    close = Some(id.clone());
                }
                if let Some(c) = hit.close {
                    if c.on_hover_text("Close the tab (Ctrl+W). The workflow is already saved.").clicked() {
                        close = Some(id.clone());
                    }
                }
            }
            if ui.add(egui::Button::new(RichText::new("+").size(18.0)).min_size(Vec2::new(34.0, 34.0))).on_hover_text("New workflow (Ctrl+N)").clicked() {
                self.shell.sheet = Sheet::New;
            }
            ui.menu_button("▾", |ui| {
                if ui.selectable_label(on_dash, "Dashboard").clicked() {
                    go_dash = true;
                    ui.close();
                }
                for id in self.shell.tabs.clone() {
                    let Some(w) = self.shell.open.get(&id) else { continue };
                    let on = self.shell.page == Page::Workflow(id.clone());
                    if ui.selectable_label(on, w.title()).clicked() {
                        show = Some(id.clone());
                        ui.close();
                    }
                }
                ui.separator();
                if ui.button("New workflow (Ctrl+N)").clicked() {
                    self.shell.sheet = Sheet::New;
                    ui.close();
                }
            }).response.on_hover_text(if from > 0 || to < ids.len() { format!("All open tabs ({} of {} are shown)", to - from, ids.len()) } else { "All open tabs".to_string() });
            if go_dash {
                self.flush();
                self.shell.page = Page::Dashboard;
                self.sync_nys_on_page_change(None);
                self.refresh_entries();
            }
            if let Some(id) = show {
                self.show_workflow(&id);
            }
            if let Some(id) = close {
                self.close_tab(&id);
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.spacing_mut().item_spacing.x = 10.0;
                if ui.add(egui::Button::new("Settings").min_size(Vec2::new(0.0, 32.0))).clicked() {
                    self.flush();
                    self.shell.page = Page::Settings;
                    self.sync_nys_on_page_change(None);
                }
                let search = ui.add(egui::Button::new(RichText::new(search_label).color(theme::muted(&ctx))).min_size(Vec2::new(search_w, 32.0)));
                if search.clicked() {
                    self.shell.sheet = Sheet::Palette;
                    self.shell.palette_q.clear();
                }
                // the busy chip and its queue popover (activity.rs): only while something runs or waits (review I-12: an always-on "Idle" is noise)
                self.busy_chip(ui, &activity);
            });
        });
    }

    /// File dialog for a `.nyx` file; shows what is inside before anything is saved.
    pub fn pick_nyx_file(&mut self) {
        let Some(p) = rfd::FileDialog::new()
            .add_filter("nyx workflow", &["nyx"])
            .add_filter("nyx script", &["nys"])
            .add_filter("nyx project (JSON)", &["json"])
            .add_filter("nyx results (HDF5)", &["h5"])
            .pick_file()
        else {
            return;
        };
        self.open_received(p);
    }

    pub fn open_received(&mut self, p: PathBuf) {
        let ext = p.extension().and_then(|e| e.to_str()).unwrap_or("").to_lowercase();
        if ext != "nys" {
            self.nys.open = false;
        }
        if ext == "h5" {
            let title = p.file_stem().and_then(|s| s.to_str()).unwrap_or("Results").to_string();
            self.new_draft(&title, Start::Results(p));
        } else if ext == "nyx" {
            let ins = nyx_engine::facade::store::archive::inspect(&p, &nyx_engine::facade::store::archive::Limits::default());
            self.shell.open_file = Some((p, ins));
            self.shell.sheet = Sheet::Open;
        } else if ext == "nys" {
            self.open_nys_file(p);
        } else {
            let title = p.file_stem().and_then(|s| s.to_str()).unwrap_or("Imported project").trim_end_matches(".nyx").to_string();
            self.new_draft(&title, Start::Example(p));
        }
    }
}

/// Which of the workflow tabs are drawn (ADR 124): `[from, to)`, the first run of whole tabs, starting as early as possible, that fits in `avail` and holds the
/// active tab. A tab that does not fit whole is not drawn; at least one tab is always drawn when there is one.
pub fn fit_window(widths: &[f32], gap: f32, avail: f32, active: Option<usize>) -> (usize, usize) {
    let n = widths.len();
    if n == 0 {
        return (0, 0);
    }
    let reach = |from: usize| {
        let (mut sum, mut to) = (0.0, from);
        while to < n {
            let need = widths[to] + if to > from { gap } else { 0.0 };
            if sum + need > avail {
                break;
            }
            sum += need;
            to += 1;
        }
        to.max(from + 1).min(n)
    };
    for from in 0..n {
        let to = reach(from);
        if active.is_none_or(|a| a < to) || from == n - 1 {
            return (from, to);
        }
    }
    (0, n)
}

/// What decides that a spec changed (ADR 124): the hash of the spec without `active`. Which physics is on show is the window's state; choosing another one must not
/// write a version of the workflow nor reread the workspace. The next real change stores it with the rest.
pub fn spec_key(spec: &str) -> String {
    match serde_json::from_str::<serde_json::Value>(spec) {
        Ok(mut v) => {
            if let Some(o) = v.as_object_mut() {
                o.remove("active");
            }
            hash_bytes(v.to_string().as_bytes())
        }
        Err(_) => hash_bytes(spec.as_bytes()),
    }
}

/// Parameters of a run: the dimensions of the geometry and the wavelength, in SI units, from the concept card of the spec.
pub fn params_of(json: &str) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    if let Ok(v) = serde_json::from_str::<serde_json::Value>(json) {
        let c = nyx_engine::store_link::card_of(&v);
        for d in &c.geometry.dims {
            let key: String = d.name.chars().map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '_' }).collect();
            let key = key.trim_matches('_').to_string();
            if !key.is_empty() {
                m.entry(key).or_insert(d.m);
            }
        }
        if let Some(w) = c.wavelength_m {
            m.insert("wavelength".into(), w);
        }
    }
    m
}

fn load_logo(ctx: &egui::Context) -> Option<egui::TextureHandle> {
    let bytes = include_bytes!("../../../docs/brand/nyx-mark.png");
    // the mark is 286 px and drawn at about 38: scale it once with a good filter, or the small drawing shimmers
    let img = image::load_from_memory(bytes).ok()?.to_rgba8();
    let img = image::imageops::resize(&img, 96, 96, image::imageops::FilterType::Lanczos3);
    let size = [img.width() as usize, img.height() as usize];
    Some(ctx.load_texture("nyx-mark", egui::ColorImage::from_rgba_unmultiplied(size, img.as_raw()), egui::TextureOptions::LINEAR))
}

impl App {
    /// "Stop this run?": every way of cancelling a solve (Esc, the Cancel buttons) asks first.
    fn cancel_dialog(&mut self, ctx: &egui::Context) {
        if !self.shell.confirm_cancel {
            return;
        }
        if self.busy.is_none() {
            self.shell.confirm_cancel = false;
            return;
        }
        let (mut stop, mut keep) = (false, false);
        let child_workers = self.child_workers;
        let esc_closed = crate::kit::modal(ctx, "cancel", 460.0, |ui| {
            ui.label(RichText::new("Stop this run?").strong().size(18.0));
            let msg = if child_workers {
                "The solver process stops immediately. Earlier results stay as they are, and the run is recorded as cancelled."
            } else {
                "The solver stops at its next safe point; a factorisation in progress has to finish first. Earlier results stay as they are, and the run is recorded as cancelled."
            };
            ui.label(crate::kit::muted(ui, msg));
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if crate::kit::danger(ui, "Stop the run").clicked() {
                    stop = true;
                }
                if crate::kit::primary(ui, "Keep running").clicked() {
                    keep = true;
                }
            });
        });
        if stop {
            self.cancel_job();
        }
        if stop || keep || esc_closed {
            self.shell.confirm_cancel = false;
        }
    }
}

impl App {
    /// Makes the window look the way Settings says: light, dark or the system's (followed live, also when the system changes while nyx runs),
    /// High contrast, reduced motion, and the zoom (a change made with Ctrl +/- or the View menu is saved).
    pub fn sync_look(&mut self, ctx: &egui::Context) {
        let Some(ws) = &self.shell.ws else { return };
        let s = &ws.settings;
        let dark = match s.theme.as_str() {
            "dark" => true,
            "light" => false,
            _ => ctx.system_theme() == Some(egui::Theme::Dark),
        };
        let want = theme::Look { dark, high_contrast: theme::resolve_contrast(&s.contrast), reduce_motion: s.reduce_motion };
        if theme::look(ctx) != want {
            theme::apply_look(ctx, want);
        }
        self.shell.dark = dark;
        #[cfg(windows)]
        if let Some(m) = &mut self.shell.native_menu {
            m.set_dark(dark);
        }
        let z = ctx.zoom_factor();
        if let Some(pending) = self.shell.pending_zoom {
            if (z - pending).abs() <= 1e-4 {
                self.shell.pending_zoom = None;
                self.shell.last_zoom = z;
            } else {
                // `set_zoom_factor` takes effect on the next pass; keep waiting rather than clobbering saved settings.
                return;
            }
        }
        let (base, want_zoom) = resolve_effective_scale(
            &s.scale_mode,
            s.zoom,
            self.shell.display_phys,
            nyx_scale_env(),
            self.shell.script_scale,
        );
        self.shell.base_scale = base;
        if nyx_scale_env().is_none()
            && self.shell.script_scale.is_none()
            && (z - self.shell.last_zoom).abs() > 1e-4
        {
            self.shell.last_zoom = z;
            let mult = (z / base).clamp(0.5, 3.0);
            if let Some(ws) = &mut self.shell.ws {
                if (ws.settings.zoom - mult).abs() > 1e-4 {
                    ws.settings.zoom = mult;
                    let _ = ws.save_settings();
                }
            }
        } else if (want_zoom - z).abs() > 1e-4 {
            self.apply_zoom_factor(ctx, want_zoom);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tab_strip_draws_whole_tabs_only_and_keeps_the_active_one() {
        let w = [100.0; 6];
        // all fit: 6 * 100 + 5 * 10 = 650
        assert_eq!(fit_window(&w, 10.0, 650.0, Some(5)), (0, 6));
        // four fit (430); the active tab is the first: the window starts at the first tab
        assert_eq!(fit_window(&w, 10.0, 450.0, Some(0)), (0, 4));
        // the active tab is the last: the window moves until it holds it, no tab is cut
        let (from, to) = fit_window(&w, 10.0, 450.0, Some(5));
        assert_eq!((from, to), (2, 6));
        // nothing is active (the dashboard is shown): from the first tab
        assert_eq!(fit_window(&w, 10.0, 450.0, None), (0, 4));
        // not even one fits: the active tab is drawn anyway
        assert_eq!(fit_window(&w, 10.0, 50.0, Some(3)), (3, 4));
        assert_eq!(fit_window(&[], 10.0, 50.0, None), (0, 0));
    }

    #[test]
    fn params_of_uses_clean_parameter_names_without_parameter_prefix() {
        let mut eng = nyx_engine::Engine::new();
        crate::examples::blank(&mut eng, "ems", false).unwrap();
        eng.call("set_param", &serde_json::json!({ "name": "w", "value": 5e-7 })).unwrap();
        eng.call("set_param", &serde_json::json!({ "name": "h_si", "value": 2.2e-7 })).unwrap();
        let json = eng.project().to_json();
        let p = params_of(&json);
        assert_eq!(p.get("w").copied(), Some(5e-7));
        assert_eq!(p.get("h_si").copied(), Some(2.2e-7));
        assert!(!p.contains_key("parameter_w"));
        assert!(!p.contains_key("parameter_h_si"));
    }

    #[test]
    fn switching_between_unsaved_drafts_preserves_each_spec_and_close_tab_reloads_remaining() {
        let mut app = App::with_context(egui::Context::default());
        app.new_draft("Draft Electrostatic", Start::Blank { physics: "dfs".into(), three_d: false });
        let id_a = app.shell.tabs[0].clone();
        assert_eq!(app.active().as_deref(), Some("dfs"));
        assert_eq!(app.shell.loaded, Some((id_a.clone(), "e1".into())));

        app.new_draft("Draft Solid", Start::Blank { physics: "sms".into(), three_d: false });
        let id_b = app.shell.tabs[1].clone();
        assert_eq!(app.active().as_deref(), Some("sms"));
        assert_eq!(app.shell.loaded, Some((id_b.clone(), "e1".into())));

        // Switch back to Draft A: must reload Draft A's spec ("dfs") into the engine, not leave Draft B's ("sms")
        app.show_workflow(&id_a);
        assert_eq!(app.shell.page, Page::Workflow(id_a.clone()));
        assert_eq!(app.shell.loaded, Some((id_a.clone(), "e1".into())));
        assert_eq!(app.active().as_deref(), Some("dfs"));
        assert!(app.shell.open[&id_a].dir.is_none());

        // Switch to Draft B again, then close Draft B: must switch to and reload Draft A ("dfs")
        app.show_workflow(&id_b);
        assert_eq!(app.active().as_deref(), Some("sms"));
        app.close_tab(&id_b);
        assert_eq!(app.shell.page, Page::Workflow(id_a.clone()));
        assert_eq!(app.shell.loaded, Some((id_a.clone(), "e1".into())));
        assert_eq!(app.active().as_deref(), Some("dfs"));

        // Closing the last tab returns to Dashboard and clears loaded
        app.close_tab(&id_a);
        assert_eq!(app.shell.page, Page::Dashboard);
        assert_eq!(app.shell.loaded, None);
    }

    #[test]
    fn the_spec_key_ignores_the_physics_on_show_and_nothing_else() {
        let mut eng = nyx_engine::Engine::new();
        crate::examples::blank(&mut eng, "ems", false).unwrap();
        eng.call("add_physics", &serde_json::json!({ "physics": "sms" })).unwrap();
        let a = eng.project().to_json();
        eng.call("set_active", &serde_json::json!({ "physics": "sms" })).unwrap();
        let b = eng.project().to_json();
        eng.call("set_active", &serde_json::json!({ "physics": "ems" })).unwrap();
        assert_ne!(a, b, "the saved text does name the physics on show");
        assert_eq!(spec_key(&a), spec_key(&b), "a switch of the physics on show is not a change of the workflow");
        eng.call("set_param", &serde_json::json!({ "name": "w", "value": 5e-7 })).unwrap();
        assert_ne!(spec_key(&a), spec_key(&eng.project().to_json()), "a parameter is a change");
    }

    #[test]
    fn choosing_the_physics_on_show_writes_no_version() {
        let mut app = App::with_context(egui::Context::default());
        let root = std::env::temp_dir().join(format!("nyx-active-switch-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        app.attach_workspace(root.clone());
        app.new_draft("Two physics", Start::Blank { physics: "ems".into(), three_d: false });
        let id = app.shell.tabs[0].clone();
        app.cmd("add_physics", serde_json::json!({ "physics": "sms" }));
        app.flush();
        let version = |a: &App| a.shell.open[&id].dir.as_ref().map(|d| d.wf.version);
        let before = version(&app);
        assert!(before.is_some(), "the first change made the folder");
        let other = if app.active().as_deref() == Some("ems") { "sms" } else { "ems" };
        app.cmd("set_active", serde_json::json!({ "physics": other }));
        app.flush();
        assert_eq!(version(&app), before, "a switch of the physics on show wrote a version");
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn high_dpi_scaling_helpers_and_zoom_persistence_work_across_restarts() {
        assert_eq!(parse_scale_str("1.5"), Some(1.5));
        assert_eq!(parse_scale_str("5.0"), Some(3.0));
        assert_eq!(parse_scale_str("0.1"), Some(0.5));
        assert_eq!(parse_scale_str("0.0"), None);
        assert_eq!(parse_scale_str("-1"), None);
        assert_eq!(parse_scale_str("nan"), None);

        assert_eq!(parse_scale_mode("auto"), None);
        assert_eq!(parse_scale_mode("125%"), Some(1.25));
        assert_eq!(parse_scale_mode("200%"), Some(2.0));

        assert_eq!(auto_scale_for_display(3840, 2160, 1.0), 2.0);
        assert_eq!(auto_scale_for_display(2560, 1440, 1.0), 1.5);
        assert_eq!(auto_scale_for_display(1920, 1080, 1.0), 1.0);
        assert_eq!(auto_scale_for_display(3840, 2160, 2.0), 1.0);

        // Precedence: script > env > fixed scale_mode > auto display scale * user zoom
        assert_eq!(
            resolve_effective_scale("auto", 1.25, Some((3840, 2160, 1.0)), Some(1.75), Some(1.5)),
            (1.5, 1.5)
        );
        assert_eq!(
            resolve_effective_scale("100%", 1.5, Some((3840, 2160, 1.0)), Some(1.75), None),
            (1.75, 1.75)
        );
        assert_eq!(
            resolve_effective_scale("auto", 1.1, Some((3840, 2160, 1.0)), None, None),
            (2.0, 2.2)
        );
        assert_eq!(
            resolve_effective_scale("150%", 1.0, Some((3840, 2160, 1.0)), None, None),
            (1.5, 1.5)
        );

        let (inner_4k, _, exceeds_4k) = compute_startup_window_size([1400.0, 860.0], [900.0, 600.0], 2.0, Some([3840.0, 2160.0]));
        assert_eq!(inner_4k, [2800.0, 1720.0]);
        assert!(!exceeds_4k);
        let (inner_small, min_small, exceeds_small) = compute_startup_window_size([1400.0, 860.0], [900.0, 600.0], 1.0, Some([1366.0, 768.0]));
        assert_eq!(inner_small, [1350.0, 720.0]);
        assert_eq!(min_small, [900.0, 600.0]);
        assert!(exceeds_small);

        // Zoom persistence: attach_workspace + sync_look must never overwrite saved zoom on startup before egui commits new_zoom_factor
        let root = std::env::temp_dir().join(format!("nyx-zoom-persist-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let mut ws = Workspace::open(&root).unwrap();
        ws.settings.zoom = 1.6;
        ws.save_settings().unwrap();

        let mut app = App::with_context(egui::Context::default());
        app.shell.display_phys = Some((1920, 1080, 1.0));
        app.attach_workspace(root.clone());
        assert_eq!(app.shell.settings().zoom, 1.6);
        assert_eq!(Workspace::open(&root).unwrap().settings.zoom, 1.6);

        let ctx = app.ctx.clone();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            app.shell_ui(ui);
        });
        out.textures_delta.clear();
        assert_eq!(Workspace::open(&root).unwrap().settings.zoom, 1.6);
        assert!((app.ctx.zoom_factor() - 1.6).abs() < 1e-4);

        let _ = std::fs::remove_dir_all(&root);
    }
}
