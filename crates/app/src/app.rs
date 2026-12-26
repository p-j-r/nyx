// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The application: the state of the window around one `nyx_engine::Engine`, and the window layout.
//!
//! `App` holds the engine (the project, the mesh it built, the results, the jobs), the mesh and results on show and the viewport. Every action
//! of the window is an engine command (`Engine::call`) or one of its job methods; the window keeps only what is about drawing. Anything slow
//! (a mesh build, a solve) is an engine job; only one runs at a time, and the window polls the engine each frame. A solve has a progress
//! handle: the toolbar shows its current stage and a Cancel button (Esc too), and the stage log it writes is part of the result.
//! `with_context` builds the state without a window, which is how the tests drive it.

use crate::colormap::Colormap;
use crate::examples;
use crate::state::*;
use crate::viewport::{Content, Viewport};
use eframe::egui::{self, Color32, RichText};
use nyx_connect::{Env, HostInfo, Status};
use nyx_engine::facade::geom::model::FeatureList;
use nyx_engine::facade::physics::SolveResult;
use nyx_engine::facade::Progress;
use nyx_engine::{Engine, MeshSettings, QueueOpts};
use serde_json::{json, Value};
use std::collections::{HashMap, VecDeque};
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;
use std::time::Instant;

/// Choices of the File > New dialog.
pub struct NewDialog {
    pub physics: String,
    pub three_d: bool,
}

/// UI state for the Settings -> COMPUTING hardware-aware performance card.
#[derive(Debug)]
pub struct ComputeUiState {
    pub hw: nyx_engine::facade::store::hardware::HardwareSnapshot,
    pub prefs: nyx_engine::facade::store::compute::ComputePreferences,
    pub cal_rx:
        Option<Receiver<Result<nyx_engine::facade::store::compute::BandwidthCalibration, String>>>,
    pub cal_error: Option<String>,
}

impl ComputeUiState {
    pub fn detect() -> Self {
        Self {
            hw: nyx_engine::facade::store::hardware::probe_hardware(),
            prefs: nyx_engine::facade::store::compute::read_compute_preferences()
                .unwrap_or_default(),
            cal_rx: None,
            cal_error: None,
        }
    }

    pub fn refresh(&mut self) {
        self.hw = nyx_engine::facade::store::hardware::probe_hardware();
        self.prefs =
            nyx_engine::facade::store::compute::read_compute_preferences().unwrap_or_default();
    }
}

/// Work waiting for the running job to finish (the latest request wins).
pub enum Queued {
    Open(PathBuf),
    Rebuild,
}

/// What a running engine job is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JobKind {
    Mesh,
    Solve,
    /// the two solves of a mesh convergence check
    Convergence,
    /// reading a results file, meshing its project again and checking the mesh (the draft workflow is made when it ends)
    Open,
}

/// A job of this window that waits in the engine's queue behind the running one (ADR 87).
pub struct WinJob {
    pub id: u64,
    pub kind: JobKind,
    pub label: String,
    pub cancellable: bool,
}

/// Result of running a `.nys` script on a background thread.
pub struct NysRunResult {
    pub engine: Box<Engine>,
    pub model: Option<Arc<nyx_engine::MeshedModel>>,
    pub results: Vec<(String, Arc<SolveResult>)>,
    pub printed: Vec<String>,
    pub value: Value,
    pub calls: u64,
    pub seconds: f64,
    pub target_wf: Option<String>,
}

/// A message from a background worker thread to the window.
pub enum Msg {
    NysDone(Result<NysRunResult, String>),
    /// the trial mesh of an edit (the number in the tuple is the edit it was made for, `Feedback::generation`)
    Size(Result<nyx_engine::preview::SizePreview, String>),
    /// the polarization of a result, with the result it was computed from
    Polarization {
        physics: String,
        result: Arc<SolveResult>,
        analysis: Result<nyx_engine::analysis::ModeAnalysis, String>,
    },
}

/// Snapshot of the live model and results saved when previewing a sweep or historical run point.
pub struct LivePreviewBackup {
    pub doc: Doc,
    pub results: Vec<ResultView>,
    pub current: Option<usize>,
    pub show_results: bool,
}

pub struct App {
    pub engine: Engine,
    pub doc: Doc,
    pub tab: Tab,
    pub vp: Viewport,
    pub results: Vec<ResultView>,
    pub current: Option<usize>,
    pub show_results: bool,
    /// the Reduce form of the Results tab (integrals, extremes and fractions of the field on show: the engine commands of ADR 90)
    pub reduce: crate::state::ReduceForm,
    pub tx: Sender<(u64, Msg)>,
    pub rx: Receiver<(u64, Msg)>,
    pub busy: Option<(String, Instant)>,
    /// the running engine job: its number, its progress/cancel handle and whether it can be cancelled
    pub job: Option<(u64, Arc<Progress>, bool)>,
    pub job_kind: Option<JobKind>,
    /// solves and convergence checks asked for while another job runs: they wait in the engine's queue in this order and become the running job
    /// one after the other
    pub waiting: Vec<WinJob>,
    /// the Queue panel is open
    pub show_queue: bool,
    /// scripted runs: cancel the running job at this time (`cancel_after SECONDS`)
    pub cancel_at: Option<Instant>,
    /// a mesh build or file open asked for while another job was running; it starts when that job is done
    pub queued: Option<Queued>,
    pub status: String,
    pub error: Option<String>,
    pub show_edges: bool,
    pub show_numbers: bool,
    /// the condition (index in the active physics) whose boundaries are being picked on the mesh
    pub picking: Option<usize>,
    /// the boundary numbers picked so far
    pub picked: Vec<i32>,
    pub project_path: Option<PathBuf>,
    pub geometry_dirty: bool,
    /// the geometry and mesh settings as being edited; they go into the engine when the mesh is built or a solve starts
    pub geom_edit: FeatureList,
    pub mesh_edit: MeshSettings,
    pub geom_ui: crate::geomui::State,
    /// why a condition (index in the active physics) does not resolve on the mesh
    pub rule_errors: HashMap<usize, String>,
    /// the boundary numbers each condition of the active physics picks on the mesh on show
    pub bc_labels: Vec<Vec<i32>>,
    /// region numbers with their names, for the Materials tab
    pub domain_names: Vec<(i32, String)>,
    /// the conditions or the mesh changed: resolve them again
    pub rules_dirty: bool,
    /// selectors that pick what was just clicked in the viewport
    pub suggestions: Vec<String>,
    pub bottom_open: bool,
    /// the File > New dialog while it is open
    pub new_dialog: Option<NewDialog>,
    pub nys: crate::sheets::ScriptSheet,
    /// cached engine command names for live `.nys` syntax highlighting
    pub nys_commands: Arc<std::collections::HashSet<String>>,
    pub script: VecDeque<String>,
    pub settle: u32,
    /// a script with `wait off` carries on while a job runs (to shoot a running job and the queue); by default it waits for the job
    pub script_free: bool,
    /// the sweep started from the window, if any (sweepui.rs)
    pub sweep: Option<crate::sweepui::Active>,
    /// colour-vision simulation applied to the screenshots of a script (`cvd protan|deutan|tritan|none`)
    pub shot_cvd: Option<crate::cvd::Kind>,
    pub shot_pending: Arc<AtomicBool>,
    pub shell: crate::shell::Shell,
    pub colormap: Colormap,
    /// the last convergence check: its answer, whether one is running, and the settings of the next
    pub convergence: Option<Value>,
    /// the validated state of a physics as the engine last said it (the plot asks every frame; the state changes only with a solve, a check or an edit)
    pub validated_cache:
        std::cell::RefCell<Option<(std::time::Instant, String, nyx_engine::validated::Validated)>>,
    /// the results files being written on engine jobs (job id, path): they do not make the window busy, a failure is shown when they end
    pub exports: HashMap<u64, String>,
    /// run metadata `(wf_id, exp, rid, target)` for async `results.h5` export byte-size patching (`Y6`)
    pub export_runs: HashMap<u64, (String, String, String, String)>,
    /// solved project snapshots per physics code for specific staleness diagnostics (`I4`)
    pub solved_projects: HashMap<String, nyx_engine::Project>,
    /// two-way hover & click state synchronized between inspector panels and viewport
    pub canvas_hover: CanvasHover,
    /// the title of the results file being opened on a job, `Some` from the request until the draft workflow is made
    pub opening: Option<String>,
    pub conv_factor: f64,
    pub conv_tol: f64,
    pub conv_grids: usize,
    pub conv_match: String,
    pub conv_extrapolate: String,
    pub conv_quantities: String,
    /// the `nyx-mcp` program the Connect menu registers with Claude (found at start, or picked by the user)
    pub mcp_server: Option<PathBuf>,
    /// the Connect menu: what each AI app's config says about nyx (installed apps only) and the last thing done
    pub connect_status: Vec<HostInfo>,
    pub connect_note: Option<String>,
    pub ctx: egui::Context,
    /// the problem and the size of the edits in the Geometry tab, and what a trial mesh said (`feedback.rs`)
    pub feedback: crate::feedback::Feedback,
    /// quiet, opt-out update checker against GitHub Releases (`update.rs`)
    pub updater: crate::update::UpdateChecker,
    /// in-RAM anonymous session friction counters (never written to disk or sent automatically)
    pub session_signals: crate::feedback::SessionSignals,
    /// state of the two-tier opt-in Feedback modal (`feedback.rs`)
    pub user_feedback: crate::feedback::FeedbackForm,
    /// last observed inspector tab so user-initiated tab switches can be counted cleanly
    pub(crate) last_signal_tab: Tab,
    /// work that follows a solve, one piece per frame (`shell::Deferred`)
    pub deferred: VecDeque<crate::shell::Deferred>,
    /// form state of the Materials tab's on-demand download / import panel
    pub mat_fetch: crate::state::MaterialFetchForm,
    /// cached study parameter maps keyed by `(physics_id, study_kind)` so switching study kinds preserves edits
    pub study_params_cache: HashMap<(String, String), Value>,
    /// whether this window runs solves in isolated child worker processes (`solve_in_child_processes`)
    pub child_workers: bool,
    /// hardware snapshot, compute profile preferences, and calibration state for Settings
    pub compute_ui: ComputeUiState,
    /// last seen surface / viewport state for multi-frame repaint bursts on resize, maximize, scale, or theme change
    last_inner_rect: Option<egui::Rect>,
    last_maximized: Option<bool>,
    last_ppp: Option<f32>,
    last_dark: Option<bool>,
    repaint_burst: u8,
    /// Cached `shell::is_wsl()` flag so swapchain/pointer repaint workarounds stay gated to WSLg.
    pub(crate) is_wslg: bool,
    /// Pending inspector tab jump requested from the viewport right-click context menu.
    pub(crate) vp_jump_tab: Option<Tab>,
    /// Cached `geomdrive::evaluate(&self.geom_edit)` summary so idle frames avoid re-evaluating CSG.
    pub(crate) geom_eval_cache: std::cell::RefCell<Option<GeomEvalCache>>,
    #[cfg(test)]
    pub(crate) geom_eval_count: std::cell::Cell<u64>,
    /// Monotonic edit counter incremented on project mutations to skip idle `spec_json()` undo polling.
    pub(crate) edit_revision: u64,
    pub(crate) undo_last_checked: Option<(String, String, u64, FeatureList, MeshSettings)>,
    #[cfg(test)]
    pub(crate) undo_spec_json_count: std::cell::Cell<u64>,
    /// Saved live results/mesh while previewing a sweep point or recorded run.
    pub(crate) live_preview_backup: Option<LivePreviewBackup>,
    /// 3D clip plane state when viewing Geometry/Mesh (`!show_results`).
    pub(crate) mesh_clip_axis: Option<u8>,
    pub(crate) mesh_clip_offset: f32,
    pub(crate) mesh_clip_invert: bool,
    pub(crate) slice_hud_open: bool,
    /// Optional 0-based mode index to focus when a single-point solve CTA completes.
    pub(crate) pending_mode_after_solve: Option<usize>,
    /// Third collapsible selection sidebar state when in classic desktop mode.
    pub(crate) classic_picker: crate::picker::PickerState,
    /// Temporarily staged active workflow picker while `wfview::workflow_ui` removes `OpenWf` for borrowing.
    pub(crate) staged_picker: Option<(String, crate::picker::PickerState)>,
}

#[derive(Clone, Debug)]
pub(crate) struct GeomEvalCache {
    pub geom: FeatureList,
    pub domains: Vec<(i32, String)>,
    pub regions: Vec<(String, String)>,
    pub min_x: Option<f64>,
    pub eval_ok: bool,
}

impl App {
    #[allow(dead_code)]
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        Self::new_in_workspace(
            cc,
            nyx_engine::facade::store::workspace::resolve_workspace_root(),
        )
    }

    pub fn new_in_workspace(cc: &eframe::CreationContext<'_>, root: PathBuf) -> Self {
        crate::theme::install_fonts(&cc.egui_ctx);
        let mut app = Self::with_context(cc.egui_ctx.clone());
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(m) = cc.winit_window().and_then(|w| w.current_monitor()) {
            let sz = m.size();
            let sf = m.scale_factor().max(0.5) as f32;
            app.shell.display_phys = Some((sz.width, sz.height, sf));
        }
        app.attach_workspace(root);
        app
    }

    /// The application state on an egui context; no window is needed (tests use a default context). It opens with the first example.
    pub fn with_context(ctx: egui::Context) -> Self {
        crate::theme::apply(&ctx);
        ctx.options_mut(|o| o.zoom_with_keyboard = false);
        let (tx, rx) = channel();
        let engine = Engine::new();
        let nys_commands = Arc::new(nyx_script::highlight::command_names(&engine));
        let mut app = App {
            engine,
            doc: Doc::default(),
            tab: Tab::Geometry,
            vp: Viewport::default(),
            results: vec![],
            current: None,
            show_results: false,
            reduce: Default::default(),
            tx,
            rx,
            busy: None,
            job: None,
            job_kind: None,
            waiting: vec![],
            show_queue: false,
            cancel_at: None,
            queued: None,
            status: "Ready".into(),
            error: None,
            show_edges: true,
            show_numbers: true,
            picking: None,
            picked: vec![],
            project_path: None,
            geometry_dirty: false,
            geom_edit: FeatureList::new(2),
            mesh_edit: MeshSettings::default(),
            feedback: Default::default(),
            updater: Default::default(),
            session_signals: Default::default(),
            user_feedback: Default::default(),
            last_signal_tab: Tab::Geometry,
            deferred: VecDeque::new(),
            geom_ui: Default::default(),
            rule_errors: HashMap::new(),
            bc_labels: vec![],
            domain_names: vec![],
            rules_dirty: false,
            suggestions: vec![],
            bottom_open: true,
            new_dialog: None,
            nys: Default::default(),
            nys_commands,
            script: VecDeque::new(),
            settle: 6,
            script_free: false,
            sweep: None,
            shot_cvd: None,
            shot_pending: Arc::new(AtomicBool::new(false)),
            shell: crate::shell::Shell::detached(),
            colormap: Colormap::Viridis,
            convergence: None,
            validated_cache: std::cell::RefCell::new(None),
            exports: HashMap::new(),
            export_runs: HashMap::new(),
            solved_projects: HashMap::new(),
            canvas_hover: CanvasHover::default(),
            opening: None,
            conv_factor: 0.6,
            conv_tol: 1e-3,
            conv_grids: 2,
            conv_match: "index".into(),
            conv_extrapolate: "none".into(),
            conv_quantities: String::new(),
            mcp_server: nyx_connect::find_server(),
            connect_status: vec![],
            connect_note: None,
            mat_fetch: Default::default(),
            study_params_cache: HashMap::new(),
            child_workers: false,
            compute_ui: ComputeUiState::detect(),
            ctx,
            last_inner_rect: None,
            last_maximized: None,
            last_ppp: None,
            last_dark: None,
            repaint_burst: 0,
            is_wslg: crate::shell::is_wsl(),
            vp_jump_tab: None,
            geom_eval_cache: std::cell::RefCell::new(None),
            #[cfg(test)]
            geom_eval_count: std::cell::Cell::new(0),
            edit_revision: 0,
            undo_last_checked: None,
            #[cfg(test)]
            undo_spec_json_count: std::cell::Cell::new(0),
            live_preview_backup: None,
            mesh_clip_axis: None,
            mesh_clip_offset: 1.0,
            mesh_clip_invert: false,
            slice_hud_open: false,
            pending_mode_after_solve: None,
            classic_picker: Default::default(),
            staged_picker: None,
        };
        app.engine.set_owner("gui"); // a person's requests run before an agent's (ADR 87)
        app.refresh_connect();
        let first = examples::list().into_iter().next();
        let started = match first {
            Some(e) => app
                .engine
                .call(
                    "project_open",
                    &json!({ "path": e.path.to_str().unwrap_or_default() }),
                )
                .map(|_| ())
                .map_err(|e| e.to_string()),
            None => examples::blank(&mut app.engine, "dfs", false),
        };
        if let Err(e) = started {
            app.set_error(e);
        }
        app.adopt();
        app.rebuild_mesh();
        app
    }

    /// Starts the quiet once-daily background update check unless disabled by settings, mode, or env.
    pub fn maybe_start_auto_update_check(&mut self, headless_or_script: bool) {
        let s = self.shell.settings();
        self.updater.start_auto_check(
            s.check_updates,
            s.last_update_check_secs,
            headless_or_script,
            self.ctx.clone(),
        );
    }

    /// Triggers an explicit user-requested update check against GitHub Releases.
    pub fn check_for_updates_now(&mut self) {
        self.updater.start_check(self.ctx.clone());
    }

    /// Persists user compute preferences (`mode` and optional manual caps) into per-user `config.json`.
    pub fn save_compute_preferences(&mut self) {
        if std::env::var_os("NYX_NO_USER_CONFIG").is_some() {
            return;
        }
        if let Err(e) = nyx_engine::facade::store::compute::write_compute_preferences(Some(
            &self.compute_ui.prefs,
        )) {
            self.compute_ui.cal_error = Some(format!("Could not save settings: {e}"));
        } else {
            self.compute_ui.cal_error = None;
        }
    }

    /// Runs the 2-second memory bandwidth check in the background without blocking the UI thread.
    pub fn start_compute_calibration(&mut self) {
        if self.compute_ui.cal_rx.is_some() {
            return;
        }
        let (tx, rx) = channel();
        self.compute_ui.cal_rx = Some(rx);
        self.compute_ui.cal_error = None;
        let ctx = self.ctx.clone();
        std::thread::spawn(move || {
            let res = nyx_engine::run_hardware_calibration(Some(1500), true);
            let _ = tx.send(res);
            ctx.request_repaint();
        });
    }

    pub(crate) fn poll_compute_calibration(&mut self) {
        let Some(rx) = self.compute_ui.cal_rx.as_ref() else {
            return;
        };
        match rx.try_recv() {
            Ok(Ok(cal)) => {
                self.compute_ui.cal_rx = None;
                self.compute_ui.prefs.calibration = Some(cal);
                self.compute_ui.cal_error = None;
            }
            Ok(Err(e)) => {
                self.compute_ui.cal_rx = None;
                self.compute_ui.cal_error = Some(e);
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => {}
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                self.compute_ui.cal_rx = None;
            }
        }
    }

    // ------------------------------------------------------------- the engine

    /// Runs an engine command and reports its error in the status bar. `None` after an error.
    pub fn cmd(&mut self, name: &str, args: Value) -> Option<Value> {
        match self.engine.call(name, &args) {
            Ok(v) => {
                self.edit_revision = self.edit_revision.wrapping_add(1);
                Some(v)
            }
            Err(e) => {
                self.set_error(format!("{name}: {e}"));
                None
            }
        }
    }

    /// The code of the active physics, if the project has one.
    pub fn active(&self) -> Option<String> {
        let p = self.engine.project();
        p.active
            .clone()
            .or_else(|| p.physics.first().map(|s| s.physics.clone()))
    }

    /// The display name of a physics from its descriptor.
    pub fn physics_name(&self, id: &str) -> String {
        self.engine
            .registry()
            .get(id)
            .map(|p| p.name().to_string())
            .unwrap_or_else(|| id.to_string())
    }

    /// The window's copies of what is edited (geometry, mesh settings) are taken from the engine's project: after a project was opened or made.
    pub fn adopt(&mut self) {
        self.geom_edit = self.engine.project().geometry.clone();
        self.mesh_edit = self.engine.project().mesh.clone();
        self.edit_revision = self.edit_revision.wrapping_add(1);
        self.undo_last_checked = None;
        self.feedback.reset();
        self.geometry_dirty = false;
        self.picking = None;
        self.picked.clear();
        self.suggestions.clear();
    }

    /// Hands the geometry and mesh settings being edited to the engine. False (and an error shown) when the engine refuses them.
    pub fn push_edits(&mut self) -> bool {
        // both edits are checked before either is applied, so a mesh edit that is refused cannot leave the geometry edit applied (a half-pushed
        // project); each command checks its own argument again when it runs
        if self.geom_edit != self.engine.project().geometry {
            if let Err(e) = self.geom_edit.validate() {
                self.session_signals.record_validation_error();
                self.set_error(format!("geometry: {e}"));
                return false;
            }
        }
        if self.mesh_edit != self.engine.project().mesh
            && !(self.mesh_edit.h > 0.0 && self.mesh_edit.h.is_finite())
        {
            self.session_signals.record_validation_error();
            self.set_error("mesh: the element size must be a positive finite number");
            return false;
        }
        if self.geom_edit != self.engine.project().geometry {
            let g = serde_json::to_value(&self.geom_edit).unwrap_or(Value::Null);
            if self.cmd("set_geometry", json!({ "geometry": g })).is_none() {
                return false;
            }
            self.prune_stale_materials();
        }
        if self.mesh_edit != self.engine.project().mesh {
            let args = mesh_settings_args(&self.mesh_edit);
            if self.cmd("set_mesh", args).is_none() {
                return false;
            }
        }
        true
    }

    // ------------------------------------------------------------- jobs

    pub fn set_error(&mut self, e: impl Into<String>) {
        let e = e.into();
        self.status = "Error".into();
        self.error = Some(e);
    }

    /// A job was submitted to the engine. With nothing running it is the running job; otherwise it waits in the queue behind it.
    pub(crate) fn started(&mut self, id: u64, kind: JobKind, label: String, cancellable: bool) {
        let job = WinJob {
            id,
            kind,
            label,
            cancellable,
        };
        if self.job.is_some() {
            self.status = format!(
                "{} is queued behind the running job ({} waiting)",
                job.label,
                self.waiting.len() + 1
            );
            self.error = None;
            self.waiting.push(job);
        } else {
            self.make_front(job);
        }
    }

    /// `job` is the running job: the busy label, the progress handle and the run it will record.
    fn make_front(&mut self, job: WinJob) {
        let progress = self
            .engine
            .jobs()
            .progress(job.id)
            .unwrap_or_else(Progress::new);
        self.busy = Some((job.label, Instant::now()));
        self.job = Some((job.id, progress, job.cancellable));
        self.job_kind = Some(job.kind);
        self.error = None;
    }

    /// The next waiting job becomes the running one (the engine started it by itself when the lane freed).
    fn promote_waiting(&mut self) {
        if self.job.is_none() {
            // a job held in the queue does not start, so it is not the running one until it is released
            let held = |id: u64| self.engine.jobs().info(id).is_some_and(|i| i.held);
            if let Some(i) = self.waiting.iter().position(|w| !held(w.id)) {
                let next = self.waiting.remove(i);
                self.make_front(next);
            }
        }
    }

    /// Cancels a job that waits in the queue (it never runs).
    pub fn cancel_waiting(&mut self, id: u64) {
        if self.engine.jobs().cancel(id) {
            self.session_signals.record_cancel();
            self.waiting.retain(|w| w.id != id);
            self.status = "A queued job was cancelled before it started".into();
        }
    }

    /// Asks the running solve to stop (it does so at its next check; a factorisation in progress has to finish first).
    /// Solves the active physics again on a finer mesh on its own thread and compares (the engine command `convergence_check`); the answer
    /// arrives as a message and is shown in the Study tab.
    pub fn check_convergence(&mut self) {
        let Some(active) = self.active() else { return };
        if self.refuse_unless_queueable() || !self.push_edits() {
            return;
        }
        // an engine job: it shows in the job list, reports its two solves as stages and can be cancelled; behind a running job it waits in the
        // queue and replaces a check that has not started
        let opts = QueueOpts {
            supersede: true,
            ..Default::default()
        };
        let quantities: Vec<String> = self
            .conv_quantities
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(String::from)
            .collect();
        let matching = match self.conv_match.as_str() {
            "nearest" => nyx_engine::convergence::Matching::Nearest,
            _ => nyx_engine::convergence::Matching::Index,
        };
        let limits = nyx_engine::convergence::Limits {
            grids: if self.conv_grids >= 3 { 3 } else { 2 },
            extrapolate: (self.conv_extrapolate != "none").then(|| self.conv_extrapolate.clone()),
            quantities: (!quantities.is_empty()).then_some(quantities),
            ..Default::default()
        };
        if self.active_load_error().is_some() {
            self.set_error(
                "This workflow failed to load; fix or restore it before checking convergence.",
            );
            return;
        }
        match self.engine.start_convergence_limited(
            &active,
            self.conv_factor,
            Some(self.conv_tol),
            &matching,
            &opts,
            limits,
        ) {
            Ok(id) => {
                self.waiting.retain(|w| w.kind != JobKind::Convergence);
                self.started(
                    id,
                    JobKind::Convergence,
                    "Checking convergence".into(),
                    true,
                );
            }
            Err(e) => self.set_error(format!("convergence: {e}")),
        }
    }

    /// Whether a Compute can be asked for now: not while a results file is opened (it replaces the project), and in a workspace only when nothing
    /// runs (each Compute there is one run record and the page is locked while it runs).
    pub fn can_queue_compute(&self) -> bool {
        self.job_kind != Some(JobKind::Open) && (!self.shell.active() || self.busy.is_none())
    }

    /// Unified Compute readiness check used across F5, the Compute button, Run -> Compute, and the Stale band (`E1`, `Z4`).
    pub(crate) fn can_compute(&self) -> Result<(), String> {
        let has_modal = self.shell.sheet != crate::shell::Sheet::None
            || self.shell.confirm_cancel
            || self.nys.confirm_destructive.is_some()
            || self.show_queue;
        if has_modal {
            return Err("Close the open dialog before computing.".into());
        }
        if self.active_load_error().is_some() {
            return Err("Fix or restore this workflow before computing.".into());
        }
        if self.nys.running {
            return Err("A .nys script is currently running.".into());
        }
        if self.busy.is_some() {
            return Err(if self.job_kind == Some(JobKind::Mesh) {
                "Mesh is building…".to_string()
            } else {
                let running_title = self
                    .shell
                    .run
                    .as_ref()
                    .and_then(|r| self.shell.open.get(&r.wf_id).map(|ow| ow.title()))
                    .or_else(|| self.busy.as_ref().map(|(what, _)| what.clone()))
                    .unwrap_or_else(|| "Another job".into());
                format!("{running_title} is currently running")
            });
        }
        if self.active().is_none() {
            return Err("Add a physics to this workflow before computing.".into());
        }
        if let Some(err) = self.geom_ui.error() {
            return Err(format!("Fix geometry or mesh first: {err}"));
        }
        if let Some(err) = &self.doc.mesh_error {
            return Err(format!("Fix geometry or mesh first: {err}"));
        }
        if let Some((idx, err)) = self.rule_errors.iter().min_by_key(|(i, _)| *i) {
            return Err(format!("Fix condition {} first: {err}", idx + 1));
        }
        if self.geom_edit.features.is_empty() {
            return Err("Add geometry features and build the mesh first.".into());
        }
        if self.doc.mesh.is_none() {
            return Err("There is no mesh to solve on yet — build the mesh first.".into());
        }
        Ok(())
    }

    /// True (and a message in the status bar) when a solve or a check cannot be submitted now: while a results file is being opened, which
    /// replaces the project the request would have been made for. Behind any other job the request waits in the queue.
    fn refuse_unless_queueable(&mut self) -> bool {
        if self.job_kind == Some(JobKind::Open) {
            self.status = "Opening a results file: it replaces the project; wait for it to finish or cancel it".into();
            return true;
        }
        false
    }

    /// Active picker sidebar state (`OpenWf::picker` when inside a workflow, else `classic_picker`).
    pub fn active_picker(&self) -> &crate::picker::PickerState {
        if let crate::shell::Page::Workflow(ref id) = self.shell.page {
            if let Some((ref sid, ref p)) = self.staged_picker {
                if sid == id {
                    return p;
                }
            }
            if let Some(w) = self.shell.open.get(id) {
                return &w.picker;
            }
        }
        &self.classic_picker
    }

    pub fn active_picker_mut(&mut self) -> &mut crate::picker::PickerState {
        if let crate::shell::Page::Workflow(ref id) = self.shell.page {
            if self
                .staged_picker
                .as_ref()
                .is_some_and(|(sid, _)| sid == id)
            {
                return &mut self.staged_picker.as_mut().unwrap().1;
            }
            if self.shell.open.contains_key(id) {
                return &mut self.shell.open.get_mut(id).unwrap().picker;
            }
        }
        &mut self.classic_picker
    }

    pub fn open_picker(&mut self, ctx: &egui::Context, kind: crate::picker::PickerKind) {
        self.active_picker_mut().toggle_or_open(ctx, kind);
    }

    /// True while a mesh convergence check runs.
    pub fn convergence_running(&self) -> bool {
        self.job_kind == Some(JobKind::Convergence)
    }

    /// Why the result at `i` is not up to date, in words, or `None` when it is current (productivity plan P1, ADR 84). It is stale when the engine
    /// says what it was solved from has changed (the problem key of its physics, so an edit of another physics does not count), when a newer result
    /// of the physics replaced it, or when the Geometry or Mesh tab holds edits that were not applied to the engine yet.
    pub fn stale_reason(&self, i: usize) -> Option<&'static str> {
        let rv = self.results.get(i)?;
        if rv.is_preview() {
            return None;
        }
        if let Some(id) = &rv.physics {
            match self.engine.result(id) {
                None => return Some("this result is no longer the engine's"),
                Some((r, stale)) => {
                    if !Arc::ptr_eq(r, &rv.result) {
                        return Some("a newer result of this physics replaced it");
                    }
                    if stale {
                        if let Some(solved) = self.solved_projects.get(id) {
                            let now = self.engine.project();
                            if now.geometry != solved.geometry {
                                return Some("Geometry changed since this solve");
                            }
                            if now.mesh != solved.mesh || now.mesh_for(id) != solved.mesh_for(id) {
                                return Some("Mesh settings changed since this solve");
                            }
                            if now.materials != solved.materials
                                || now.strict_material_range != solved.strict_material_range
                                || now.spec(id).map(|s| &s.materials)
                                    != solved.spec(id).map(|s| &s.materials)
                            {
                                return Some("Materials changed since this solve");
                            }
                            if now.spec(id).map(|s| (&s.bcs, &s.params))
                                != solved.spec(id).map(|s| (&s.bcs, &s.params))
                            {
                                return Some("Conditions changed since this solve");
                            }
                            if now.spec(id).map(|s| (&s.study, s.order))
                                != solved.spec(id).map(|s| (&s.study, s.order))
                            {
                                return Some("Study changed since this solve");
                            }
                        }
                        return Some("the model changed since this solve");
                    }
                }
            }
        }
        match (
            self.geom_edit != self.engine.project().geometry,
            self.mesh_edit != self.engine.project().mesh,
        ) {
            (true, true) => Some("Geometry and Mesh edits are not applied yet"),
            (true, false) => Some("Geometry edits are not applied yet"),
            (false, true) => Some("Mesh settings edits are not applied yet"),
            (false, false) => None,
        }
    }

    /// Diagnostics only (productivity plan P0): when `NYX_FRAME_LOG` names a file ending in `.csv`, appends one row per frame: wall time of the
    /// frame since the previous row, our layout and drawing time, the viewport time, and what the engine is doing (job kind, stage, seconds in
    /// the stage and in the job). Nothing is written, and nothing is read from the engine, when the variable is unset or is not such a path.
    fn frame_csv(&self, ui_ms: f64, viewport_ms: f64) {
        use std::io::Write;
        use std::sync::{Mutex, OnceLock};
        static LOG: OnceLock<Option<Mutex<(std::fs::File, Instant)>>> = OnceLock::new();
        let log = LOG.get_or_init(|| {
            let path = std::env::var("NYX_FRAME_LOG").ok().filter(|p| p.to_lowercase().ends_with(".csv"))?;
            let mut f = std::fs::File::create(path).ok()?;
            let _ = writeln!(f, "t_s,frame_dt_ms,ui_ms,viewport_ms,busy,job_kind,stage,stage_s,job_s,convergence,show_results,spans");
            Some(Mutex::new((f, Instant::now())))
        });
        let Some(log) = log else { return };
        let Ok(mut g) = log.lock() else { return };
        let now = Instant::now();
        let dt = now.duration_since(g.1).as_secs_f64() * 1e3;
        g.1 = now;
        let kind = match self.job_kind {
            Some(JobKind::Mesh) => "mesh",
            Some(JobKind::Solve) => "solve",
            Some(JobKind::Convergence) => "convergence",
            Some(JobKind::Open) => "open",
            None => "",
        };
        let (stage, stage_s) = match &self.job {
            Some((_, p, _)) => {
                let st = p.status();
                (st.stage.replace([',', '\n'], " "), st.stage_seconds)
            }
            None => (String::new(), 0.0),
        };
        let job_s = self
            .busy
            .as_ref()
            .map(|(_, t)| t.elapsed().as_secs_f64())
            .unwrap_or(0.0);
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_secs_f64() % 100000.0)
            .unwrap_or(0.0);
        let _ = writeln!(
            g.0,
            "{t:.3},{dt:.2},{ui_ms:.2},{viewport_ms:.2},{},{kind},{stage},{stage_s:.2},{job_s:.2},{},{},{}",
            self.busy.is_some() as u8,
            self.convergence_running() as u8,
            self.show_results as u8,
            crate::spans::take()
        );
        let _ = g.0.flush();
    }

    pub fn cancel_requested(&self) -> bool {
        self.job.as_ref().is_some_and(|j| j.1.is_cancelled())
    }

    pub fn cancel_job(&mut self) {
        if let Some((id, p, true)) = &self.job {
            let was_cancelled = p.is_cancelled();
            let id = *id;
            self.engine.jobs().cancel(id);
            if !was_cancelled {
                self.session_signals.record_cancel();
            }
            self.status = "Cancel requested: the job stops at its next check (a factorisation in progress has to finish first)".into();
        }
    }

    /// True (and a message in the status bar) when a job is running and a new one cannot start.
    pub(crate) fn refuse_while_busy(&mut self) -> bool {
        if let Some((what, _)) = &self.busy {
            self.status = format!(
                "Busy ({what}): wait for it to finish{}",
                if self.job.as_ref().is_some_and(|j| j.2) {
                    " or cancel it"
                } else {
                    ""
                }
            );
            return true;
        }
        false
    }

    pub fn rebuild_mesh(&mut self) {
        if self.active_load_error().is_some() {
            return;
        }
        if self.busy.is_some() {
            self.queued = Some(Queued::Rebuild);
            return;
        }
        if !self.push_edits() {
            let msg = self
                .error
                .clone()
                .unwrap_or_else(|| "Invalid geometry or mesh settings".into());
            self.doc.set_mesh_error(msg);
            self.session_signals.record_mesh_error();
            self.results.clear();
            self.current = None;
            self.show_results = false;
            return;
        }
        match self.engine.start_mesh() {
            Ok(id) => self.started(id, JobKind::Mesh, "Building mesh".into(), true),
            Err(e) => {
                let msg = format!("Geometry: {e}");
                self.doc.set_mesh_error(msg.clone());
                self.session_signals.record_mesh_error();
                self.results.clear();
                self.current = None;
                self.show_results = false;
                self.set_error(msg);
            }
        }
    }

    /// Solves run in a child process (this program started with `--job`, see `nyx_engine::worker`), so a solve that runs out of memory or crashes
    /// fails its job and not the window, and a cancel stops it at once (productivity plan P4, ADR 86). Called by `main`, not by `App::new`: a test
    /// binary must not be its own worker.
    pub fn solve_in_child_processes(&mut self) {
        self.child_workers = true;
        let root = self
            .shell
            .ws
            .as_ref()
            .map(|w| w.root.clone())
            .unwrap_or_else(nyx_engine::facade::store::workspace::resolve_workspace_root);
        configure_worker_engine(&mut self.engine, &root);
    }

    /// Loads a `.nys` script into the built-in script sheet without executing it (safety rule against untrusted files).
    pub fn open_nys_file(&mut self, path: PathBuf) {
        match std::fs::read_to_string(&path) {
            Ok(text) => {
                self.nys.code = text.trim_start_matches('\u{feff}').to_string();
                self.nys.path = Some(path.clone());
                self.nys.check_msg = None;
                self.nys.output = None;
                self.shell.sheet = crate::shell::Sheet::None;
                self.nys.open = true;
                self.status = format!("Loaded script {}", path.display());
            }
            Err(e) => self.set_error(format!("Could not read script {}: {e}", path.display())),
        }
    }

    pub fn open_path(&mut self, path: PathBuf) {
        let ext = path
            .extension()
            .and_then(|e| e.to_str())
            .unwrap_or("")
            .to_lowercase();
        if ext == "json" {
            if self.busy.is_some() {
                self.queued = Some(Queued::Open(path));
                return;
            }
            if self.shell.active() {
                self.open_received(path);
            } else {
                self.load_project(&path);
            }
            return;
        }
        if ext == "h5" {
            if self.busy.is_some() {
                self.queued = Some(Queued::Open(path));
                return;
            }
            let title = path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("Results")
                .to_string();
            self.new_draft(&title, crate::shell::Start::Results(path));
            return;
        }
        if ext == "nyx" {
            self.open_received(path);
            return;
        }
        if ext == "nys" {
            self.open_nys_file(path);
            return;
        }
        self.set_error(format!(
            "Don't know how to open '.{ext}' files (supported: .nyx.json, .nyx, .nys, .h5)"
        ));
    }

    /// Solves the active physics (with the physics it takes fields from), meshing first when the geometry or mesh settings changed.
    pub fn compute(&mut self) {
        if self.active_load_error().is_some() {
            self.set_error("This workflow failed to load; fix or restore it before computing.");
            return;
        }
        // in a workspace every Compute is one run record and the workflow page is locked while it runs, so the shell keeps one solve at a time;
        // without one a Compute behind a running job waits in the queue
        if self.refuse_unless_queueable() || (self.shell.active() && self.refuse_while_busy()) {
            return;
        }
        self.sync_rules();
        if let Some(((i, e), _)) = self
            .rule_errors
            .iter()
            .map(|(k, v)| ((*k, v.clone()), ()))
            .min_by_key(|((k, _), _)| *k)
        {
            self.session_signals.record_validation_error();
            self.set_error(format!("Condition {}: {e}", i + 1));
            return;
        }
        if !self.push_edits() {
            return;
        }
        let Some(active) = self.active() else {
            self.session_signals.record_validation_error();
            self.set_error("The project has no physics: add one in the Physics tab.");
            return;
        };
        // behind a running job the solve waits in the engine's queue; a Compute that has not started yet is replaced by this one
        let opts = QueueOpts {
            supersede: true,
            ..Default::default()
        };
        match self.engine.start_solve_with(None, &opts) {
            Ok(id) => {
                self.waiting.retain(|w| w.kind != JobKind::Solve);
                let label = format!("Solving {}", self.physics_name(&active));
                self.started(id, JobKind::Solve, label, true);
            }
            Err(e) => {
                self.session_signals.record_solve_error();
                self.set_error(e.to_string());
            }
        }
    }

    pub(crate) fn poll(&mut self) {
        self.poll_sweep();
        self.poll_material_fetch();
        self.poll_compute_calibration();
        if let Some(checked_at) = self.updater.poll() {
            if let Some(ws) = &mut self.shell.ws {
                ws.settings.last_update_check_secs = Some(checked_at);
                let _ = ws.save_settings();
            }
        }
        while let Ok((generation, msg)) = self.rx.try_recv() {
            match msg {
                Msg::NysDone(res) => self.take_nys_done(res),
                Msg::Size(out) => self.take_size(generation, out),
                Msg::Polarization {
                    physics,
                    result,
                    analysis,
                } => self.take_polarization(&physics, &result, analysis),
            }
        }
        let finished = crate::spans::span("engine_poll", || self.engine.poll());
        let n_finished = finished.len();
        for (id, outcome) in finished {
            // a results file written on a job: it never held the window, only a failure is shown; on success patch true byte size (`Y6`)
            if let Some(path) = self.exports.remove(&id) {
                let meta = self.export_runs.remove(&id);
                if let Err(e) = outcome {
                    self.error = Some(format!("Results file {path}: {e}"));
                } else if let Some((wf_id, exp, rid, target)) = meta {
                    if let Ok(md) = std::fs::metadata(&target) {
                        let bytes = md.len();
                        if let Some(w) = self.shell.open.get_mut(&wf_id) {
                            if !w.read_only {
                                if let Some(d) = w.dir.as_mut() {
                                    let mut arts = d
                                        .runs(&exp)
                                        .0
                                        .into_iter()
                                        .find(|r| r.id == rid)
                                        .map(|r| r.artifacts)
                                        .unwrap_or_default();
                                    if let Some(a) = arts
                                        .iter_mut()
                                        .find(|a| a.kind == "result" || a.path.ends_with(".h5"))
                                    {
                                        a.bytes = bytes;
                                    } else {
                                        arts.push(nyx_engine::facade::store::runs::Artifact {
                                            kind: "result".into(),
                                            path: format!("blobs/{rid}.h5"),
                                            bytes,
                                        });
                                    }
                                    let patch = nyx_engine::facade::store::runs::RunPatch {
                                        artifacts: Some(arts),
                                        ..Default::default()
                                    };
                                    if d.patch_run(&exp, &rid, patch).is_ok() {
                                        if w.exp == exp {
                                            w.reload_runs();
                                        }
                                        self.defer(crate::shell::Deferred::RefreshEntries);
                                    }
                                }
                            }
                        }
                    }
                }
                continue;
            }
            // a job that waited in the queue and is already over (the engine started it when the one before it ended) is the running one now; a
            // job that is none of ours (replaced by a newer request, or cancelled in the queue) has nothing to show
            if self.job.as_ref().map(|j| j.0) != Some(id) {
                match self.waiting.iter().position(|w| w.id == id) {
                    Some(i) if self.job.is_none() => {
                        let w = self.waiting.remove(i);
                        self.make_front(w);
                    }
                    _ => continue,
                }
            }
            // only the job that is running clears the busy state
            let (started, job_log) = if self.job.as_ref().map(|j| j.0) == Some(id) {
                let log = self.engine.jobs().log(id);
                self.job = None;
                (self.busy.take().map(|b| b.1), log)
            } else {
                (None, vec![])
            };
            self.forget_validated();
            let kind = self.job_kind.take();
            let took = started.map(|s| s.elapsed().as_secs_f64()).unwrap_or(0.0);
            match (kind, outcome) {
                (Some(JobKind::Mesh), Ok(_)) => {
                    self.take_model();
                    let (c, f) = self
                        .doc
                        .mesh
                        .as_ref()
                        .map(|m| (m.n_cells(), m.n_facets()))
                        .unwrap_or((0, 0));
                    self.status =
                        format!("Mesh built: {c} cells, {f} boundary facets ({took:.2} s)");
                    self.geometry_dirty = false;
                }
                (Some(JobKind::Mesh), Err(nyx_engine::facade::physics::Error::Cancelled)) => {
                    self.error = None;
                    self.status = format!(
                        "Mesh build cancelled after {took:.1} s; the previous mesh is unchanged"
                    );
                }
                (Some(JobKind::Mesh), Err(e)) => {
                    let msg = format!("Geometry: {e}");
                    self.doc.set_mesh_error(msg.clone());
                    self.session_signals.record_mesh_error();
                    self.results.clear();
                    self.current = None;
                    self.show_results = false;
                    self.set_error(msg);
                }
                (Some(JobKind::Convergence), Ok(v)) => {
                    for rv in &mut self.results {
                        if let Some(phys) = &rv.physics {
                            if let Some((r, _)) = self.engine.result(phys) {
                                rv.result = r.clone();
                            }
                        }
                    }
                    self.convergence = Some(v);
                    self.note_check_in_run();
                    self.status = format!("Convergence checked ({took:.1} s)");
                }
                (
                    Some(JobKind::Convergence),
                    Err(nyx_engine::facade::physics::Error::Cancelled),
                ) => {
                    self.error = None;
                    self.status = format!("Convergence check cancelled after {took:.1} s");
                }
                (Some(JobKind::Convergence), Err(e)) => self.set_error(format!("convergence: {e}")),
                (Some(JobKind::Open), Ok(summary)) => self.finish_open(&summary),
                (Some(JobKind::Open), Err(nyx_engine::facade::physics::Error::Cancelled)) => {
                    self.opening = None;
                    self.shell.opening_run = None;
                    self.status = "Opening the results file cancelled; nothing was changed".into();
                }
                (Some(JobKind::Open), Err(e)) => {
                    self.opening = None;
                    self.shell.opening_run = None;
                    self.set_error(e.to_string());
                }
                (Some(JobKind::Solve), Ok(summary)) => {
                    self.take_solved_with_log(&summary, &job_log)
                }
                (Some(JobKind::Solve), Err(nyx_engine::facade::physics::Error::Cancelled)) => {
                    self.error = None;
                    self.record_end(
                        nyx_engine::facade::store::runs::RunStatus::Cancelled,
                        None,
                        &job_log,
                    );
                    self.status = format!(
                        "Solve cancelled after {took:.1} s; the previous results are unchanged"
                    );
                }
                (Some(JobKind::Solve), Err(e)) => {
                    self.session_signals.record_solve_error();
                    self.record_end(
                        nyx_engine::facade::store::runs::RunStatus::Failed,
                        Some(e.to_string()),
                        &job_log,
                    );
                    self.set_error(e.to_string())
                }
                (None, _) => {}
            }
            self.promote_waiting();
        }
        self.promote_waiting();
        // one piece of the work that follows a solve, never in the frame that took a result (that frame has enough to do)
        if n_finished == 0 {
            self.run_deferred();
        }
    }

    /// Takes the mesh the engine has now (a new mesh clears the results of the old one).
    fn take_model(&mut self) {
        let Some(m) = self.engine.model().cloned() else {
            return;
        };
        if self.doc.model.as_ref().is_some_and(|d| Arc::ptr_eq(d, &m)) {
            return;
        }
        self.doc.set_model(m, "generated geometry");
        self.after_mesh_change();
    }

    /// A solve came back: the mesh it used, and one result view per physics it solved.
    pub(crate) fn take_solved(&mut self, summary: &Value) {
        self.take_solved_with_log(summary, &[]);
    }

    pub(crate) fn take_solved_with_log(&mut self, summary: &Value, job_log: &[String]) {
        self.live_preview_backup = None;
        crate::spans::span("take_model", || self.take_model());
        let Some(mesh) = self.doc.mesh.clone() else {
            return;
        };
        // a job that finished after the project changed again, or after a newer job, can come back with results the engine did not keep (`stored`
        // false): they are not shown and not recorded as the run on screen
        let all: Vec<&Value> = summary["results"]
            .as_array()
            .into_iter()
            .flatten()
            .collect();
        let solved: Vec<String> = all
            .iter()
            .filter(|r| r["stored"] != json!(false))
            .filter_map(|r| r["physics"].as_str().map(str::to_string))
            .collect();
        if solved.is_empty() && !all.is_empty() {
            self.shell.run = None;
            self.status = "A solve finished after the model changed again; its result was not kept (solve again)".into();
            return;
        }
        let active = self.active();
        let mut last_secs = 0.0;
        let mut live: Option<Arc<SolveResult>> = None;
        let proj_snap = self.engine.project().clone();
        for id in &solved {
            let Some((result, stale)) = self.engine.result(id) else {
                continue;
            };
            let result = result.clone();
            if !stale {
                self.solved_projects.insert(id.clone(), proj_snap.clone());
            }
            let name = self.physics_name(id);
            last_secs = result.seconds;
            let rmesh = self
                .doc
                .model
                .as_ref()
                .map(|m| m.result_mixed_mesh(&result))
                .unwrap_or_else(|| mesh.clone());
            let rv = crate::spans::span("result_view", || {
                ResultView::new(name, Some(id.clone()), result.clone(), &rmesh)
            });
            // the polarization is computed beside the frame and arrives through the channel (`feedback.rs`): the cost grows with the cells
            // (8 to 9 ms at 9,500 cells in 3D, 41 ms for the 8,000 cells of the silicon-on-sapphire example) and the frame has 33 ms
            self.start_polarization(id);
            if active.as_deref() == Some(id.as_str()) {
                live = Some(result);
            }
            self.push_result(rv);
        }
        if let Some(r) = live {
            // the run record is written on a later frame (`run_deferred`): file writes, 9 to 17 ms, are not part of showing the result
            self.shell.live_run = None;
            if let Some(rc) = self.shell.run.take() {
                self.defer(crate::shell::Deferred::Record {
                    rc,
                    result: r,
                    job_log: job_log.to_vec(),
                });
            }
        }
        // the result on show is the active physics' one
        if let Some(i) = active.and_then(|a| {
            self.results
                .iter()
                .position(|r| r.physics.as_deref() == Some(a.as_str()))
        }) {
            self.current = Some(i);
        }
        if let Some(mode_idx) = self.pending_mode_after_solve.take() {
            if let Some(i) = self.current {
                let rv = &mut self.results[i];
                if !rv.sols.is_empty() {
                    rv.set_sol(mode_idx);
                }
            }
        }
        let name = self
            .current
            .map(|i| self.results[i].name.clone())
            .unwrap_or_default();
        self.status = format!("{name}: solved in {last_secs:.2} s");
        self.tab = Tab::Results;
        self.last_signal_tab = Tab::Results;
    }

    /// Starts the work that was asked for while a job was running, once nothing is running.
    pub(crate) fn run_queued(&mut self) {
        if self.busy.is_some() {
            return;
        }
        match self.queued.take() {
            Some(Queued::Open(path)) => self.open_path(path),
            Some(Queued::Rebuild) => self.rebuild_mesh(),
            None => {}
        }
    }

    fn push_result(&mut self, rv: ResultView) {
        if let Some(i) = self.results.iter().position(|r| r.name == rv.name) {
            self.results[i] = rv;
            self.current = Some(i);
        } else {
            self.results.push(rv);
            self.current = Some(self.results.len() - 1);
        }
        self.show_results = true;
        self.vp.fit_token += 1;
        // in the window of the shell a new result opens its tab beside the field (ADR 124)
        if self.shell.active() {
            if let Some(w) = self.shell.current_mut() {
                w.tab = Tab::Results;
                w.sub = crate::shell::Sub::Main;
            }
            self.tab = Tab::Results;
            self.last_signal_tab = Tab::Results;
        }
    }

    fn after_mesh_change(&mut self) {
        self.live_preview_backup = None;
        self.results.clear();
        self.current = None;
        self.show_results = false;
        self.picking = None;
        self.picked.clear();
        self.vp.fit_token += 1;
        self.sync_rules();
    }

    /// True when the active result should display the bottom analysis/sweep/S-parameter drawer.
    pub fn has_bottom_results_plot(&self) -> bool {
        let Some(i) = self.current else { return false };
        let Some(rv) = self.results.get(i) else {
            return false;
        };
        rv.sols.len() > 1
            || nyx_engine::facade::physics::cqed::DrivenPortData::of(&rv.result).is_some()
    }

    /// True when the viewport is currently displaying a sweep/run point preview instead of live results.
    pub fn is_previewing(&self) -> bool {
        self.current
            .and_then(|i| self.results.get(i))
            .is_some_and(ResultView::is_preview)
            || self.live_preview_backup.is_some()
    }

    /// Enters non-mutating result preview for a sweep point or stored `results.h5` without touching edit buffers.
    pub fn enter_preview_result(
        &mut self,
        label: String,
        run_id: Option<String>,
        mesh: Arc<nyx_engine::facade::MixedDiscretisation>,
        model: Option<Arc<nyx_engine::MeshedModel>>,
        results: std::collections::BTreeMap<String, Arc<SolveResult>>,
        mode_idx: usize,
    ) {
        if self.live_preview_backup.is_none() {
            self.live_preview_backup = Some(LivePreviewBackup {
                doc: std::mem::take(&mut self.doc),
                results: std::mem::take(&mut self.results),
                current: self.current.take(),
                show_results: self.show_results,
            });
        }
        self.doc = Doc::default();
        self.doc.set_preview_mesh(mesh, model);
        self.results.clear();
        let active = self.active();
        if let Some(mesh) = self.doc.mesh.as_ref() {
            for (phys, r) in results {
                let rmesh = self
                    .doc
                    .model
                    .as_ref()
                    .map(|m| m.result_mixed_mesh(&r))
                    .unwrap_or_else(|| mesh.clone());
                let mut rv = ResultView::new(self.physics_name(&phys), Some(phys), r, &rmesh);
                rv.origin = crate::state::ResultOrigin::Preview {
                    label: label.clone(),
                    run_id: run_id.clone(),
                };
                if !rv.sols.is_empty() {
                    rv.set_sol(mode_idx);
                }
                self.results.push(rv);
            }
        }
        self.current = active
            .as_deref()
            .and_then(|a| {
                self.results
                    .iter()
                    .position(|r| r.physics.as_deref() == Some(a))
            })
            .or_else(|| (!self.results.is_empty()).then_some(0));
        self.show_results = !self.results.is_empty();
        self.picking = None;
        self.picked.clear();
        self.vp.fit_token += 1;
        self.sync_rules();
    }

    /// Restores the live model and results snapshot saved before entering a point preview.
    pub fn return_to_live_results(&mut self) {
        if let Some(bak) = self.live_preview_backup.take() {
            self.doc = bak.doc;
            self.results = bak.results;
            self.current = bak.current;
            self.show_results = bak.show_results;
            self.picking = None;
            self.picked.clear();
            self.vp.fit_token += 1;
            self.sync_rules();
        } else if self
            .current
            .and_then(|i| self.results.get(i))
            .is_some_and(ResultView::is_preview)
        {
            self.results.retain(|r| !r.is_preview());
            self.current = (!self.results.is_empty()).then_some(0);
            self.show_results = self.current.is_some();
        }
    }

    /// Resolves the selectors of the conditions of the active physics to the boundary numbers of the mesh on show (to draw them and to
    /// report a selector that selects nothing), and reads the names of the regions.
    pub fn sync_rules(&mut self) {
        self.rules_dirty = false;
        let prev_err_count = self.rule_errors.len();
        self.rule_errors.clear();
        self.bc_labels.clear();
        let Some(model) = self.doc.model.clone() else {
            return;
        };
        self.domain_names = model.regions();
        let Some(active) = self.active() else { return };
        let Some(spec) = self.engine.project().spec(&active).cloned() else {
            return;
        };
        use nyx_engine::facade::physics::LabelResolver;
        for (i, bc) in spec.bcs.iter().enumerate() {
            let applies_to_domain = self.engine.registry().get(&active).is_some_and(|p| {
                p.bc_kinds().iter().any(|k| {
                    k.kind == bc.kind && k.applies == nyx_engine::facade::physics::Applies::Domain
                })
            });
            let r = if applies_to_domain {
                LabelResolver::domains(model.as_ref(), &bc.on)
            } else {
                LabelResolver::boundaries(model.as_ref(), &bc.on)
            };
            match r {
                Ok(l) => self
                    .bc_labels
                    .push(if applies_to_domain { vec![] } else { l }),
                Err(e) => {
                    self.bc_labels.push(vec![]);
                    self.rule_errors.insert(i, e.to_string());
                }
            }
        }
        if self.rule_errors.len() > prev_err_count {
            self.session_signals.record_validation_error();
        }
    }

    // ------------------------------------------------------------- files

    pub fn save_project(&mut self, as_new: bool) {
        if self.active_load_error().is_some() {
            self.set_error("This workflow failed to load; fix or restore it before saving.");
            return;
        }
        let path = if as_new || self.project_path.is_none() {
            rfd::FileDialog::new()
                .add_filter("nyx project (JSON)", &["json"])
                .set_file_name("project.nyx.json")
                .save_file()
        } else {
            self.project_path.clone()
        };
        let Some(path) = path else { return };
        if !self.push_edits() {
            return;
        }
        if self
            .cmd(
                "project_save",
                json!({ "path": path.to_str().unwrap_or_default() }),
            )
            .is_some()
        {
            self.status = format!("Saved {}", path.display());
            self.project_path = Some(path);
        }
    }

    /// File > Export as script: the project as a script that rebuilds it (`project_script`, ADR 94), written where an agent finds it by name, the
    /// MCP server's `scripts` folder. The window's buffered edits are pushed first, as Save does, so the script is what the person sees.
    pub fn export_script(&mut self) {
        if self.active_load_error().is_some() {
            self.set_error("This workflow failed to load; fix or restore it before exporting.");
            return;
        }
        if !self.push_edits() {
            return;
        }
        let Some(r) = self.cmd("project_script", json!({})) else {
            return;
        };
        let (Some(text), form) = (
            r["script"].as_str(),
            r["form"].as_str().unwrap_or("commands"),
        ) else {
            return;
        };
        // a name an agent can give to `script_run path=...`: letters, digits, - and _
        let stem: String = self
            .engine
            .project()
            .title
            .trim()
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                    c.to_ascii_lowercase()
                } else {
                    '_'
                }
            })
            .collect();
        let stem = if stem.trim_matches('_').is_empty() {
            "project".to_string()
        } else {
            stem.trim_matches('_').chars().take(60).collect()
        };
        let dir = nyx_script::mcp_dir().join("scripts");
        let _ = std::fs::create_dir_all(&dir);
        let Some(path) = rfd::FileDialog::new()
            .add_filter("nyx script", &["nys"])
            .set_directory(&dir)
            .set_file_name(format!("{stem}.nys"))
            .save_file()
        else {
            return;
        };
        match std::fs::write(&path, text) {
            Ok(()) => {
                let how = if form == "commands" {
                    ""
                } else {
                    " (one block, not command by command)"
                };
                self.status = format!("Exported {}{how}. An agent runs it with script_run path \"{stem}\" and allow_destructive.", path.display());
            }
            Err(e) => self.set_error(format!("Could not write the file: {e}")),
        }
    }

    pub fn load_project(&mut self, path: &std::path::Path) {
        if self.busy.is_some() {
            self.queued = Some(Queued::Open(path.to_path_buf()));
            return;
        }
        if self
            .cmd(
                "project_open",
                json!({ "path": path.to_str().unwrap_or_default() }),
            )
            .is_some()
        {
            self.convergence = None;
            self.study_params_cache.clear();
            self.solved_projects.clear();
            self.adopt();
            self.project_path = Some(path.to_path_buf());
            self.rebuild_mesh();
            self.status = format!("Loaded {}", path.display());
        }
    }

    pub fn load_example(&mut self, i: usize) {
        let Some(e) = examples::list().into_iter().nth(i) else {
            self.set_error("There are no examples: the `examples` folder was not found next to the program (set NYX_EXAMPLES).");
            return;
        };
        if self
            .cmd(
                "project_open",
                json!({ "path": e.path.to_str().unwrap_or_default() }),
            )
            .is_some()
        {
            self.convergence = None;
            self.study_params_cache.clear();
            self.solved_projects.clear();
            self.adopt();
            self.project_path = None;
            self.rebuild_mesh();
            self.tab = Tab::Geometry;
            self.status = format!("Loaded example: {}", e.title);
        }
    }

    /// CSV of the current solution: coordinates of every dof and all fields.
    pub fn result_csv(&self) -> Option<String> {
        let (i, mesh) = (self.current?, self.doc.mesh.clone()?);
        let rv = &self.results[i];
        let mesh = self
            .doc
            .model
            .as_ref()
            .map(|m| m.result_mixed_mesh(&rv.result))
            .unwrap_or(mesh);
        let sol = rv.solution();
        let order = rv.result.order as usize;
        let co = mesh.dof_coordinates_lagrange(order);
        let d = mesh.dim;
        let mut s = String::new();
        s += &format!("% {} | {} | {}\n", rv.name, sol.label, self.doc.source);
        s += "% x,y";
        if d == 3 {
            s += ",z";
        }
        for f in &sol.fields {
            s += &format!(",{} [{}]", f.name, f.unit);
        }
        s += "\n";
        for n in 0..mesh.n_dofs_lagrange(order) {
            let mut row: Vec<String> = (0..d).map(|k| format!("{:.12e}", co[n * d + k])).collect();
            for f in &sol.fields {
                row.push(format!("{:.12e}", f.values()[n]));
            }
            s += &row.join(",");
            s += "\n";
        }
        Some(s)
    }

    pub fn export_csv(&mut self) {
        let Some(s) = self.result_csv() else {
            self.set_error("Nothing to export: solve something first.");
            return;
        };
        let Some(path) = rfd::FileDialog::new()
            .add_filter("CSV", &["csv"])
            .set_file_name("results.csv")
            .save_file()
        else {
            return;
        };
        match std::fs::write(&path, s) {
            Ok(()) => self.status = format!("Exported {}", path.display()),
            Err(e) => self.set_error(format!("Could not write the file: {e}")),
        }
    }

    /// Writes the polarization analysis of the result on show: `csv` (one row per mode) or `svg` (the Poincare sphere).
    pub fn export_analysis(&mut self, kind: &str) {
        let Some(a) = self.current.and_then(|i| self.results[i].analysis.as_ref()) else {
            self.set_error("This result has no polarization analysis.");
            return;
        };
        let (text, filter, name) = match kind {
            "svg" => (a.sphere_svg(480.0), "SVG", "poincare_sphere.svg"),
            _ => (a.csv(), "CSV", "polarization.csv"),
        };
        let Some(path) = rfd::FileDialog::new()
            .add_filter(filter, &[kind])
            .set_file_name(name)
            .save_file()
        else {
            return;
        };
        match std::fs::write(&path, text) {
            Ok(()) => self.status = format!("Exported {}", path.display()),
            Err(e) => self.set_error(format!("Could not write the file: {e}")),
        }
    }

    pub fn fill_nys_from_model(&mut self) {
        let _ = self.push_edits();
        if let Ok(v) = self.engine.call("project_script", &json!({})) {
            if let Some(s) = v["script"].as_str() {
                self.nys.code = s.to_string();
                self.nys.check_msg = None;
            }
        }
    }

    pub fn open_nys_script(&mut self) {
        if self.shell.active() && !matches!(self.shell.page, crate::shell::Page::Workflow(_)) {
            return;
        }
        if let crate::shell::Page::Workflow(ref id) = self.shell.page {
            self.shell.nys_owner = Some(id.clone());
        }
        self.shell.sheet = crate::shell::Sheet::None;
        self.nys.open = true;
        if self.nys.code.trim().is_empty() {
            self.fill_nys_from_model();
        }
    }

    /// The key and the button of the script: opens the dock, or closes it when it is open.
    pub fn toggle_nys_script(&mut self) {
        if self.shell.active() && !matches!(self.shell.page, crate::shell::Page::Workflow(_)) {
            return;
        }
        if self.nys.open {
            self.nys.open = false;
        } else {
            self.open_nys_script();
        }
    }

    fn nys_root(&self) -> PathBuf {
        if let crate::shell::Page::Workflow(id) = &self.shell.page {
            if let Some(d) = self.shell.open.get(id).and_then(|w| w.dir.as_ref()) {
                return d.root.clone();
            }
        }
        if let Some(p) = self.nys.path.as_ref().and_then(|p| p.parent()) {
            if !p.as_os_str().is_empty() {
                return p.to_path_buf();
            }
        }
        if let Some(ws) = &self.shell.ws {
            return ws.root.clone();
        }
        if let Ok(base) = nyx_engine::path_guard::private_runtime_base() {
            if let Ok(unsaved) = nyx_engine::path_guard::ensure_private_subpath(
                &base,
                &["nyx_runs", "unsaved"],
                0o700,
            ) {
                return unsaved;
            }
            return base;
        }
        let fallback = nyx_engine::shared_queue::default_workspace()
            .join("nyx_runs")
            .join("unsaved");
        let _ = std::fs::create_dir_all(&fallback);
        fallback
    }

    pub fn check_nys_script(&mut self) {
        let _ = self.push_edits();
        let mut eng = Engine::new();
        if let Ok(spec) = self.spec_json() {
            let _ = eng.call("project_load", &json!({ "json": spec }));
        }
        let name = self
            .nys
            .path
            .as_ref()
            .and_then(|p| p.file_name())
            .and_then(|n| n.to_str())
            .unwrap_or("script.nys");
        let code = self.nys.code.trim_start_matches('\u{feff}');
        let opts = nyx_script::Options::new(self.nys_root());
        match nyx_script::host::check(&mut eng, name, code, &nyx_script::Limits::default(), &opts) {
            Ok(()) => {
                self.nys.check_msg = Some(Ok(
                    "Static check passed: syntax and nyx commands are valid.".into(),
                ));
                self.nys.error_lines =
                    crate::sheets::parse_error_lines(&self.nys.check_msg, &self.nys.output);
            }
            Err(e) => {
                self.session_signals.record_script_check_error();
                self.nys.check_msg = Some(Err(e));
                self.nys.error_lines =
                    crate::sheets::parse_error_lines(&self.nys.check_msg, &self.nys.output);
            }
        }
    }

    #[allow(dead_code)]
    pub fn run_nys_script(&mut self) {
        self.run_nys_script_with(false);
    }

    pub fn run_nys_script_with(&mut self, confirmed_destructive: bool) {
        if self.nys.running || self.refuse_while_busy() {
            self.nys.confirmed_destructive = false;
            return;
        }
        self.nys.confirmed_destructive = false;
        if nyx_script::find_worker().is_none() {
            let msg = "nyx-script-worker was not found next to nyx (build it with `cargo build --release -p nyx-script-worker` or set NYX_SCRIPT_WORKER).".to_string();
            self.nys.output = Some(Err(msg.clone()));
            self.set_error(msg);
            return;
        }
        let _ = self.push_edits();
        let spec = self
            .spec_json()
            .unwrap_or_else(|_| self.engine.project().to_json());
        let code = self.nys.code.trim_start_matches('\u{feff}').to_string();
        let name = self
            .nys
            .path
            .as_ref()
            .and_then(|p| p.file_name())
            .and_then(|n| n.to_str())
            .unwrap_or("script.nys")
            .to_string();
        let root = self.nys_root();
        let ws_root = self
            .shell
            .ws
            .as_ref()
            .map(|w| w.root.clone())
            .unwrap_or_else(nyx_engine::facade::store::workspace::resolve_workspace_root);
        let child_workers = self.child_workers;
        let target_wf = match &self.shell.page {
            crate::shell::Page::Workflow(wid) => Some(wid.clone()),
            _ => self.shell.nys_owner.clone(),
        };
        self.nys.running = true;
        self.nys.check_msg = None;
        self.nys.output = None;
        self.status = format!("Running {name}...");
        let (tx, ctx) = (self.tx.clone(), self.ctx.clone());
        std::thread::spawn(move || {
            let started = Instant::now();
            let mut eng = Engine::new();
            if child_workers {
                configure_worker_engine(&mut eng, &ws_root);
            }
            eng.set_owner("gui");
            let _ = eng.call("project_load", &json!({ "json": spec }));
            let opts = nyx_script::Options::new(root);
            let mut pols: Vec<(String, Arc<SolveResult>, nyx_engine::analysis::ModeAnalysis)> =
                vec![];
            let res = nyx_script::host::run_with_destructive(
                &mut eng,
                &name,
                &code,
                &nyx_script::Limits::default(),
                &opts,
                confirmed_destructive,
            )
            .map(|out| {
                let model = eng.model().cloned();
                let mut results = vec![];
                for s in &eng.project().physics {
                    if let Some((r, _)) = eng.result(&s.physics) {
                        let r = r.clone();
                        if let Ok(a) = eng.polarization(&s.physics) {
                            pols.push((s.physics.clone(), r.clone(), a));
                        }
                        results.push((s.physics.clone(), r));
                    }
                }
                NysRunResult {
                    engine: Box::new(eng),
                    model,
                    results,
                    printed: out.printed,
                    value: out.value,
                    calls: out.calls,
                    seconds: started.elapsed().as_secs_f64(),
                    target_wf,
                }
            });
            let _ = tx.send((0, Msg::NysDone(res)));
            for (physics, result, analysis) in pols {
                let _ = tx.send((
                    0,
                    Msg::Polarization {
                        physics,
                        result,
                        analysis: Ok(analysis),
                    },
                ));
            }
            ctx.request_repaint();
        });
    }

    fn take_nys_done(&mut self, res: Result<NysRunResult, String>) {
        self.nys.running = false;
        match res {
            Err(e) => {
                self.session_signals.record_script_run_error();
                self.nys.output = Some(Err(e.clone()));
                self.nys.error_lines =
                    crate::sheets::parse_error_lines(&self.nys.check_msg, &self.nys.output);
                self.set_error(e);
            }
            Ok(out) => {
                let project_json = out.engine.project().to_json();
                self.engine = *out.engine;
                if self.child_workers {
                    self.solve_in_child_processes();
                }
                self.convergence = None;
                self.study_params_cache.clear();
                self.solved_projects.clear();
                self.adopt();
                self.forget_validated();
                if let Some(m) = out.model {
                    self.doc.set_model(m, "script");
                    self.after_mesh_change();
                } else {
                    self.doc.clear_mesh();
                    self.after_mesh_change();
                    self.rebuild_mesh();
                }
                let active = self.active();
                let mut active_res: Option<Arc<SolveResult>> = None;
                let proj_snap = self.engine.project().clone();
                if let Some(mesh) = self.doc.mesh.clone() {
                    for (phys, r) in &out.results {
                        if self.engine.result(phys).is_some_and(|(_, stale)| !stale) {
                            self.solved_projects.insert(phys.clone(), proj_snap.clone());
                        }
                        let name = self.physics_name(phys);
                        let rmesh = self
                            .doc
                            .model
                            .as_ref()
                            .map(|m| m.result_mixed_mesh(r))
                            .unwrap_or_else(|| mesh.clone());
                        let rv = ResultView::new(name, Some(phys.clone()), r.clone(), &rmesh);
                        if active.as_deref() == Some(phys.as_str()) {
                            active_res = Some(r.clone());
                        }
                        self.push_result(rv);
                    }
                }
                if let Some(i) = active.as_ref().and_then(|a| {
                    self.results
                        .iter()
                        .position(|r| r.physics.as_deref() == Some(a.as_str()))
                }) {
                    self.current = Some(i);
                }
                let record_wf = out.target_wf.or_else(|| match &self.shell.page {
                    crate::shell::Page::Workflow(wid) => Some(wid.clone()),
                    _ => None,
                });
                if let Some(wid) = record_wf {
                    if self.shell.open.contains_key(&wid) && self.ensure_dir(&wid) {
                        if self.shell.loaded.as_ref().map(|l| &l.0) == Some(&wid) {
                            self.flush();
                        }
                        if let Some(r) =
                            active_res.or_else(|| out.results.first().map(|(_, r)| r.clone()))
                        {
                            let eid = self
                                .shell
                                .open
                                .get(&wid)
                                .map(|w| w.exp.clone())
                                .unwrap_or_else(|| "e1".into());
                            let spec = self.spec_json().unwrap_or(project_json);
                            let params = crate::shell::params_of(&spec);
                            let rc = crate::shell::RunCtx {
                                wf_id: wid,
                                exp: eid,
                                spec_json: spec,
                                params,
                                started: Instant::now(),
                            };
                            self.shell.live_run = self.record_ok(rc, &r, &[]);
                        }
                    }
                }
                let mut lines = out.printed;
                if !out.value.is_null() {
                    lines.push(serde_json::to_string_pretty(&out.value).unwrap_or_default());
                }
                lines.push(format!(
                    "{} engine commands in {:.2} s",
                    out.calls, out.seconds
                ));
                self.nys.output = Some(Ok(lines.join("\n")));
                self.nys.error_lines =
                    crate::sheets::parse_error_lines(&self.nys.check_msg, &self.nys.output);
                self.status = format!(
                    "Script finished: {} engine commands in {:.2} s",
                    out.calls, out.seconds
                );
            }
        }
    }

    fn open_dialog(&mut self) {
        if let Some(p) = rfd::FileDialog::new()
            .add_filter("nyx files", &["nyx", "nys", "json", "h5"])
            .add_filter("nyx projects (JSON)", &["json"])
            .add_filter("nyx workflow archives", &["nyx"])
            .add_filter("nyx scripts", &["nys"])
            .add_filter("nyx results (HDF5)", &["h5"])
            .pick_file()
        {
            self.open_path(p);
        }
    }

    /// Replaces the project by a new blank one (nothing is kept of the old geometry, conditions or results).
    pub fn new_project(&mut self, physics: &str, three_d: bool, what: &str) {
        match examples::blank(&mut self.engine, physics, three_d) {
            Ok(()) => {
                self.convergence = None;
                self.study_params_cache.clear();
                self.solved_projects.clear();
                self.adopt();
                self.project_path = None;
                self.rebuild_mesh();
                self.tab = Tab::Geometry;
                self.status = format!("New simulation: {what}. Set the geometry, materials and conditions, then Compute (F5).");
            }
            Err(e) => self.set_error(e),
        }
    }

    // ------------------------------------------------------------- layout

    fn menu_bar(&mut self, ui: &mut egui::Ui) {
        egui::MenuBar::new().ui(ui, |ui| {
            ui.menu_button("File", |ui| {
                if ui.button("New... (Ctrl+N)").clicked() {
                    ui.close();
                    self.new_dialog = Some(NewDialog {
                        physics: self.active().unwrap_or_else(|| "dfs".into()),
                        three_d: false,
                    });
                }
                if ui.button("Open... (Ctrl+O)").clicked() {
                    ui.close();
                    self.open_dialog();
                }
                if ui.button("Save project (Ctrl+S)").clicked() {
                    ui.close();
                    self.save_project(false);
                }
                if ui.button("Save project as...").clicked() {
                    ui.close();
                    self.save_project(true);
                }
                ui.separator();
                if ui.button("Export as script...").clicked() {
                    ui.close();
                    self.export_script();
                }
                if ui.button("Export current result as CSV...").clicked() {
                    ui.close();
                    self.export_csv();
                }
                ui.separator();
                if ui.button("Quit").clicked() {
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
                }
            });
            ui.menu_button("Examples", |ui| {
                let list = examples::list();
                if list.is_empty() {
                    ui.weak("No examples folder found (set NYX_EXAMPLES).");
                }
                for (i, e) in list.iter().enumerate() {
                    if ui.button(&e.title).clicked() {
                        ui.close();
                        self.load_example(i);
                    }
                }
            });
            let connect_menu = ui.menu_button("Connect", |ui| self.connect_menu(ui));
            if connect_menu.response.clicked() {
                self.refresh_connect();
            }
            ui.menu_button("View", |ui| {
                ui.checkbox(&mut self.show_edges, "Mesh edges");
                ui.checkbox(&mut self.show_numbers, "Boundary numbers (mesh view)");
                ui.checkbox(&mut self.bottom_open, "Results panel");
                if ui.button("Reset view").clicked() {
                    ui.close();
                    self.vp.fit_token += 1;
                }
            });
            ui.menu_button("Help", |ui| {
                ui.label("F5 computes the active physics.");
                ui.label(
                    "Pick boundaries on the mesh: Physics tab > a condition > 'Pick on mesh'.",
                );
                ui.label("The solvers are pure Rust; no Python runtime is required.");
                ui.separator();
                if ui.button("Send feedback...").clicked() {
                    ui.close();
                    self.user_feedback.status_msg = None;
                    self.shell.sheet = crate::shell::Sheet::Feedback;
                }
                if ui.button("About nyx...").clicked() {
                    ui.close();
                    self.shell.sheet = crate::shell::Sheet::About;
                }
            });
        });
    }

    /// Re-reads what Claude Code's and Claude Desktop's config files say about nyx.
    pub(crate) fn refresh_connect(&mut self) {
        self.connect_status = match (Env::detect(), &self.mcp_server) {
            (Ok(env), Some(server)) => nyx_connect::list(&env, server)
                .into_iter()
                .filter(|h| h.status != Status::NotInstalled)
                .collect(),
            _ => vec![],
        };
    }

    /// The Connect menu: one row per Claude app with a Connect/Disconnect button, so the AI interface (`nyx-mcp`)
    /// is registered without editing a config file.
    pub(crate) fn connect_menu(&mut self, ui: &mut egui::Ui) {
        ui.set_min_width(320.0);
        ui.label(RichText::new("Let Claude run nyx").strong());
        ui.weak("Registers the nyx MCP server with the app, so Claude can set up and solve simulations here.");
        ui.separator();
        let Some(server) = self.mcp_server.clone() else {
            ui.colored_label(
                crate::theme::activity_text(ui.ctx()),
                "nyx-mcp was not found next to nyx.",
            );
            ui.weak("Build it (cargo build --release -p nyx-mcp) or point to it:");
            if ui.button("Locate nyx-mcp...").clicked() {
                ui.close();
                if let Some(p) = rfd::FileDialog::new().set_title("nyx-mcp").pick_file() {
                    self.mcp_server = Some(nyx_connect::plain_path(p));
                    self.refresh_connect();
                }
            }
            return;
        };
        let Ok(env) = Env::detect() else {
            ui.colored_label(
                crate::theme::danger(ui.ctx()),
                "cannot find the home folder",
            );
            return;
        };
        if self.connect_status.is_empty() {
            ui.weak("No supported AI app found (Claude Code, Claude Desktop, Cursor, VS Code, Windsurf, Antigravity).");
            ui.weak("Paste the instructions below into your AI app and it connects nyx itself, or copy the config JSON and paste it by hand.");
        }
        for host in self.connect_status.clone() {
            let status = host.status.clone();
            ui.horizontal(|ui| {
                ui.label(RichText::new(host.name).strong());
                match &status {
                    Status::Connected => {
                        ui.colored_label(crate::theme::success(ui.ctx()), "connected")
                    }
                    Status::Stale { .. } => ui.colored_label(
                        crate::theme::activity_text(ui.ctx()),
                        "points to another nyx-mcp",
                    ),
                    Status::Unreadable { .. } => {
                        ui.colored_label(crate::theme::danger(ui.ctx()), "config unreadable")
                    }
                    Status::NotConnected | Status::NotInstalled => ui.weak("not connected"),
                };
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let unreadable = matches!(status, Status::Unreadable { .. });
                    if status == Status::Connected {
                        if ui.button("Disconnect").clicked() {
                            self.connect_note =
                                Some(match nyx_connect::disconnect(&env, host.id) {
                                    Ok(_) => format!("{}: disconnected.", host.name),
                                    Err(e) => e,
                                });
                            self.refresh_connect();
                        }
                    } else if ui
                        .add_enabled(
                            !unreadable,
                            egui::Button::new(if matches!(status, Status::Stale { .. }) {
                                "Reconnect"
                            } else {
                                "Connect"
                            }),
                        )
                        .clicked()
                    {
                        self.connect_note =
                            Some(match nyx_connect::connect(&env, host.id, &server) {
                                Ok(_) => {
                                    format!("{}: connected. {}", host.name, host.after_connect)
                                }
                                Err(e) => e,
                            });
                        self.refresh_connect();
                    }
                });
            });
            ui.horizontal(|ui| {
                ui.weak(shorten_home_path(&host.config))
                    .on_hover_text(host.config.display().to_string());
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui
                        .small_button("Copy")
                        .on_hover_text("Copy config path")
                        .clicked()
                    {
                        let full = host.config.display().to_string();
                        ui.ctx().copy_text(full.clone());
                        self.connect_note = Some(format!("Copied {full}"));
                    }
                });
            });
            if let Status::Unreadable { why } = &status {
                ui.colored_label(crate::theme::danger(ui.ctx()), why);
            }
            ui.add_space(4.0);
        }
        if let Some(n) = &self.connect_note {
            ui.separator();
            ui.label(n);
        }
        ui.separator();
        ui.horizontal(|ui| {
            ui.weak(format!("Server: {}", shorten_home_path(&server)))
                .on_hover_text(server.display().to_string());
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui
                    .small_button("Copy")
                    .on_hover_text("Copy server path")
                    .clicked()
                {
                    let full = server.display().to_string();
                    ui.ctx().copy_text(full.clone());
                    self.connect_note = Some(format!("Copied {full}"));
                }
            });
        });
        ui.horizontal_wrapped(|ui| {
            if ui.button("Copy instructions for an AI").on_hover_text("A text for any AI app that can edit files: it tells the app which file to change and what to add.").clicked() {
                ui.ctx().copy_text(nyx_connect::agent_instructions(&env, &server));
                self.connect_note = Some("Instructions copied; paste them into your AI app's chat and let it edit its own MCP configuration.".into());
            }
            if ui.button("Copy config JSON").clicked() {
                ui.ctx().copy_text(nyx_connect::snippet(&server));
                self.connect_note = Some("Config JSON copied; paste it into the mcpServers of any MCP client.".into());
            }
            if ui.button("Locate nyx-mcp...").clicked() {
                if let Some(p) = rfd::FileDialog::new().set_title("nyx-mcp").pick_file() {
                    self.mcp_server = Some(nyx_connect::plain_path(p));
                    self.refresh_connect();
                }
            }
        });
    }

    /// The File > New window: physics, 2D or 3D; Create starts a blank project.
    fn new_dialog_ui(&mut self, ctx: &egui::Context) {
        let Some(mut d) = self.new_dialog.take() else {
            return;
        };
        let (mut open, mut create, mut cancel) = (true, false, false);
        let ids: Vec<String> = self
            .engine
            .registry()
            .ids()
            .iter()
            .map(|s| s.to_string())
            .collect();
        egui::Window::new("New simulation").open(&mut open).collapsible(false).resizable(false).show(ctx, |ui| {
            egui::Grid::new("new_sim").num_columns(2).spacing([12.0, 8.0]).show(ui, |ui| {
                ui.label("Physics");
                egui::ComboBox::from_id_salt("new_physics").selected_text(self.physics_name(&d.physics)).show_ui(ui, |ui| {
                    for p in &ids {
                        ui.selectable_value(&mut d.physics, p.clone(), self.physics_name(p));
                    }
                });
                ui.end_row();
                ui.label("Space");
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut d.three_d, false, "2D (cross-section)");
                    ui.selectable_value(&mut d.three_d, true, "3D (the section swept along y)");
                });
                ui.end_row();
            });
            ui.add_space(6.0);
            ui.weak("The new project has typical materials and no boundary conditions; everything can be changed in the tabs on the left.");
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                if ui.button(RichText::new("  Create  ").strong()).clicked() {
                    create = true;
                }
                if ui.button("Cancel").clicked() {
                    cancel = true;
                }
            });
        });
        if create {
            let what = format!(
                "{}, {}",
                self.physics_name(&d.physics),
                if d.three_d { "3D" } else { "2D" }
            );
            self.new_project(&d.physics, d.three_d, &what);
        } else if open && !cancel {
            self.new_dialog = Some(d);
        }
    }

    fn toolbar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.label("Physics");
            let mut active = self.active().unwrap_or_default();
            let before = active.clone();
            let ids: Vec<String> = self.engine.project().physics.iter().map(|s| s.physics.clone()).collect();
            egui::ComboBox::from_id_salt("active_physics").selected_text(self.physics_name(&active)).show_ui(ui, |ui| {
                for p in &ids {
                    ui.selectable_value(&mut active, p.clone(), self.physics_name(p));
                }
            });
            if active != before {
                self.cmd("set_active", json!({ "physics": active }));
                self.picking = None;
                self.rules_dirty = true;
            }
            let has_mesh = self.doc.mesh.is_some();
            // behind a running job a Compute waits in the queue (without a workspace; a workspace keeps one run at a time)
            let queue_label = if self.busy.is_some() { format!("  Queue · position {}  ", self.waiting.len() + 1) } else { "  Compute  ".to_string() };
            let b = ui.add_enabled(self.can_queue_compute() && has_mesh, egui::Button::new(RichText::new(queue_label).strong().color(crate::theme::on_accent(ui.ctx()))).fill(crate::theme::accent(ui.ctx())));
            if b.on_hover_text("Solve the active physics on the current mesh (F5)").clicked() {
                self.compute();
            }
            if let Some((what, t)) = &self.busy {
                ui.spinner();
                let st = self.job.as_ref().map(|j| j.1.status()).unwrap_or_default();
                let stage = if st.stage.is_empty() { String::new() } else { format!(": {}", st.stage) };
                let pct = st.fraction.map(|f| format!(" ({:.0} %)", 100.0 * f)).unwrap_or_default();
                ui.label(format!("{what}{stage}{pct}  [{:.1} s in this stage, {:.1} s in all]", st.stage_seconds, t.elapsed().as_secs_f64()));
                if self.job.as_ref().is_some_and(|j| j.2) {
                    let cancelled = st.cancelled;
                    if cancelled {
                        // what the person waits for is the stage, not an estimate: how long it has been running
                        ui.colored_label(crate::theme::activity_text(ui.ctx()), format!("Cancel requested: waiting for the stage to end ({:.1} s so far; it stops at its next check)", st.stage_seconds));
                    }
                    if ui.add_enabled(!cancelled, egui::Button::new("Cancel")).on_hover_text("Stop the job at the next safe point (Esc). A factorisation in progress has to finish first. Earlier results stay as they are.").clicked() {
                        self.cancel_job();
                    }
                }
                if !self.waiting.is_empty() {
                    ui.label(format!("+{} queued", self.waiting.len()));
                }
                if ui.small_button("Queue").on_hover_text("What runs and what waits, with cancel, hold and pause").clicked() {
                    self.show_queue = !self.show_queue;
                }
                ui.ctx().request_repaint();
            }
            ui.separator();
            if !self.results.is_empty() {
                ui.label("Show:");
                if ui.selectable_label(!self.show_results, "mesh").clicked() {
                    self.show_results = false;
                }
                if ui.selectable_label(self.show_results, "result").clicked() {
                    self.show_results = true;
                }
            }
        });
    }

    fn status_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            if let Some(e) = self.error.clone() {
                ui.colored_label(crate::theme::danger(ui.ctx()), format!("⚠ {e}"));
                if ui.small_button("dismiss").clicked() {
                    self.error = None;
                }
            } else {
                ui.label(&self.status);
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if let Some(ref err) = self.doc.mesh_error {
                    ui.colored_label(crate::theme::danger(ui.ctx()), format!("Mesh error: {err}"));
                    return;
                }
                let order = self
                    .active()
                    .and_then(|a| self.engine.project().spec(&a).map(|s| s.order as usize))
                    .unwrap_or(2);
                if let Some(m) = &self.doc.mesh {
                    ui.weak(format!(
                        "{}  |  {}D  |  {} points  {} cells  |  P{} nodes: {}",
                        self.doc.source,
                        m.dim,
                        m.n_points(),
                        m.n_cells(),
                        order,
                        m.n_dofs_lagrange(order)
                    ));
                } else if let Some(v) = &self.doc.view {
                    ui.weak(format!(
                        "{}  |  {}D  |  view only, {} cells",
                        self.doc.source, v.dim, v.n_cells
                    ));
                }
            });
        });
    }

    /// The colour plan of the model on show (`regions.rs`): the regions of a 2D mesh keyed by material or by their own name (Settings: Colour regions
    /// by), the surfaces of a 3D mesh by boundary number (a surface has no region; the materials belong to the volume).
    ///
    /// The plan reads every physics of the project, in project order, never only the active one (ADR 123): the first physics that gives a region a
    /// material names its colour, and a region that any physics marks as a PML is an absorbing layer, drawn in one grey graded by its strength. So
    /// switching the physics on show never repaints the model.
    pub fn region_paint(&self, view: &nyx_engine::facade::ViewMesh) -> crate::regions::Paint {
        use crate::regions::{assign, assign_with_pml, keys_by_material};
        use nyx_engine::facade::physics::LabelResolver;
        use std::collections::BTreeMap;
        if view.dim == 3 {
            let labels = if view.boundary_labels.is_empty() {
                &view.tri_label
            } else {
                &view.boundary_labels
            };
            return assign(labels, |l| l.to_string(), false);
        }
        let labels = if view.domain_labels.is_empty() {
            &view.tri_label
        } else {
            &view.domain_labels
        };
        let name_of = |l: i32| {
            self.domain_names
                .iter()
                .find(|(i, _)| *i == l)
                .map_or_else(|| l.to_string(), |(_, n)| n.clone())
        };
        let by_material = self.shell.settings().region_colouring != "region";
        let mut materials: BTreeMap<String, Option<String>> = BTreeMap::new();
        let mut layers: BTreeMap<i32, f64> = BTreeMap::new();
        if let Some(model) = self.doc.model.as_ref() {
            for spec in &self.engine.project().physics {
                for (region, m) in &spec.materials {
                    let material = m.library_name().map(str::to_string);
                    let entry = materials.entry(region.clone()).or_insert(None);
                    if entry.is_none() {
                        *entry = material;
                    }
                }
                for bc in spec
                    .bcs
                    .iter()
                    .filter(|bc| matches!(bc.kind.as_str(), "pml" | "infinite_element"))
                {
                    let strength = bc
                        .params
                        .get("strength")
                        .or_else(|| bc.params.get("decay"))
                        .and_then(|v| v.as_f64())
                        .unwrap_or(3.0);
                    for l in LabelResolver::domains(model.as_ref(), &bc.on).unwrap_or_default() {
                        let e = layers.entry(l).or_insert(strength);
                        *e = e.max(strength);
                    }
                }
            }
            for d in &model.labels().domains {
                if d.kind == nyx_engine::facade::geom::model::RegionKind::Pml {
                    layers.entry(d.id).or_insert(3.0);
                }
            }
        } else {
            for &id in &self.geom_ui.pml_domain_ids() {
                layers.entry(id).or_insert(3.0);
            }
        }
        let key: HashMap<i32, String> = match (by_material, self.doc.model.as_ref()) {
            (true, Some(model)) => keys_by_material(&self.domain_names, &materials, |p| {
                LabelResolver::domains(model.as_ref(), p).unwrap_or_default()
            }),
            _ => HashMap::new(),
        };
        assign_with_pml(
            labels,
            |l| key.get(&l).cloned().unwrap_or_else(|| name_of(l)),
            true,
            &layers,
        )
    }

    fn domains_for_feature(&self, feat_id: u64) -> Vec<i32> {
        use nyx_engine::facade::geom::model::Op;
        let mut region_names: Vec<String> = Vec::new();
        for f in &self.geom_edit.features {
            if f.id as u64 == feat_id {
                region_names.push(f.name.clone());
            }
            if let Op::Overlay { regions, .. } = &f.op {
                for r in regions {
                    if r.input as u64 == feat_id {
                        region_names.push(r.name.clone());
                    }
                }
            }
        }
        if region_names.is_empty() {
            return Vec::new();
        }
        let mut out = Vec::new();
        for (&id, name) in &self.vp.domain_names {
            let base = name.split('.').next().unwrap_or(name);
            if region_names.iter().any(|rn| rn == name || rn == base) && !out.contains(&id) {
                out.push(id);
            }
        }
        out
    }

    fn feature_for_domain(&self, dom_id: i32) -> Option<u64> {
        use nyx_engine::facade::geom::model::Op;
        let dom_name = self
            .vp
            .domain_names
            .get(&dom_id)
            .map(String::as_str)
            .or_else(|| {
                self.domain_names
                    .iter()
                    .find(|(id, _)| *id == dom_id)
                    .map(|(_, n)| n.as_str())
            })?;
        let base = dom_name.split('.').next().unwrap_or(dom_name);
        for f in &self.geom_edit.features {
            if let Op::Overlay { regions, .. } = &f.op {
                if let Some(r) = regions
                    .iter()
                    .find(|r| r.name == dom_name || r.name == base)
                {
                    return Some(r.input as u64);
                }
            }
        }
        self.geom_edit
            .features
            .iter()
            .find(|f| f.name == dom_name || f.name == base)
            .map(|f| f.id as u64)
    }

    pub fn viewport_ui(&mut self, ui: &mut egui::Ui) {
        // everything on the canvas uses the colours of the canvas: dark by default, also in a light window (Settings: Canvas)
        let ink = crate::theme::ink(ui.ctx(), self.shell.settings().canvas == "theme");
        let mut bc_colors: HashMap<i32, Color32> = HashMap::new();
        for (i, labels) in self.bc_labels.iter().enumerate() {
            for &l in labels {
                bc_colors.insert(l, crate::colormap::palette(i + 3, ink.mode));
            }
        }
        let selected: Vec<i32> = if self.picking.is_some() {
            self.picked.clone()
        } else {
            vec![]
        };
        let picking = self.picking.is_some();
        let cmap = self.colormap;
        let (show_edges, show_numbers, show_results) =
            (self.show_edges, self.show_numbers, self.show_results);
        // while the geometry is being edited the exact model is drawn, not the mesh of an earlier version
        let editing_geom = self.tab == Tab::Geometry
            && (self.geometry_dirty || self.geom_edit != self.engine.project().geometry);
        let edit_geom_err = if editing_geom {
            self.geom_ui.error().map(str::to_string)
        } else {
            None
        };
        let mesh_err = self.doc.mesh_error.clone();
        let blocked_err = edit_geom_err.or(mesh_err);
        let preview = if editing_geom && blocked_err.is_none() {
            self.geom_ui.preview.clone()
        } else {
            None
        };
        let show_results = show_results && preview.is_none() && blocked_err.is_none();
        let view = if blocked_err.is_some() {
            None
        } else {
            preview.or_else(|| self.doc.view.clone())
        };

        // Drive harmonic phase φ sweep (`V11`) and mode/transient stepping (`J4`) regardless of active inspector tab
        if show_results {
            if let Some(i) = self.current {
                if let Some(rv) = self.results.get_mut(i) {
                    rv.sync_sol_warp();
                    let nsol = rv.sols.len();
                    if rv.phase_playing {
                        if rv.supports_harmonic_phase() {
                            let now = Instant::now();
                            let dt = rv
                                .last_phase_step
                                .map_or(0.0, |t| now.duration_since(t).as_secs_f32().min(0.1));
                            rv.last_phase_step = Some(now);
                            let step_rad = dt * std::f32::consts::TAU / 2.5;
                            rv.phase_rad =
                                (rv.phase_rad + step_rad).rem_euclid(std::f32::consts::TAU);
                            rv.values_cache = None;
                            rv.disp_cache = None;
                            ui.ctx()
                                .request_repaint_after(std::time::Duration::from_millis(16));
                        } else {
                            rv.phase_playing = false;
                            rv.last_phase_step = None;
                        }
                    }
                    if rv.playing && nsol > 1 {
                        let step_ms = 180u64;
                        let now = Instant::now();
                        if rv.last_step.is_none_or(|t| {
                            now.duration_since(t) >= std::time::Duration::from_millis(step_ms)
                        }) {
                            rv.set_sol((rv.sol + 1) % nsol);
                            rv.last_step = Some(now);
                        }
                        ui.ctx()
                            .request_repaint_after(std::time::Duration::from_millis(step_ms));
                    }
                }
            }
        }

        self.vp.meshing_active = self.job_kind == Some(JobKind::Mesh);
        self.vp.preview_stale = editing_geom && blocked_err.is_none();
        if editing_geom {
            let gd = self.geom_ui.domain_names_vec();
            let gb = self.geom_ui.boundary_names_vec();
            self.vp.domain_names = if gd.is_empty() {
                self.domain_names.iter().cloned().collect()
            } else {
                gd.into_iter().collect()
            };
            self.vp.boundary_names = gb.into_iter().collect();
        } else if let Some(model) = &self.doc.model {
            self.vp.domain_names = self.domain_names.iter().cloned().collect();
            self.vp.boundary_names = model
                .labels()
                .boundaries
                .iter()
                .map(|b| (b.id, b.name.clone()))
                .collect();
        } else {
            self.vp.domain_names = self.domain_names.iter().cloned().collect();
            self.vp.boundary_names.clear();
        }

        if self.tab == Tab::Geometry {
            self.vp.ext_highlight_domains = self
                .geom_ui
                .hovered_feature
                .map(|fid| self.domains_for_feature(fid as u64))
                .unwrap_or_default();
            self.vp.ext_highlight_boundaries = self.geom_ui.hovered_boundary.into_iter().collect();
        } else if self.tab != Tab::Materials {
            self.vp.ext_highlight_domains.clear();
            self.vp.ext_highlight_boundaries.clear();
        }

        let mesh_n_points = self.doc.mesh.as_ref().map(|m| m.n_points()).unwrap_or(0);
        if show_results {
            if let Some(i) = self.current {
                if let Some(rv) = self.results.get_mut(i) {
                    rv.sync_sol_warp();
                    let slice_vals = if rv.result.dim == 3 && rv.clip_axis.is_some() {
                        rv.vertex_slice_values(mesh_n_points)
                    } else {
                        None
                    };
                    self.vp.clip_axis = if rv.result.dim == 3 {
                        rv.clip_axis
                    } else {
                        None
                    };
                    self.vp.clip_offset = rv.clip_offset;
                    self.vp.clip_invert = rv.clip_invert;
                    self.vp.surface_alpha = if rv.result.dim == 3 {
                        rv.surface_alpha
                    } else {
                        1.0
                    };
                    self.vp.slice_mesh = if rv.result.dim == 3 && rv.clip_axis.is_some() {
                        self.doc.mesh.clone()
                    } else {
                        None
                    };
                    self.vp.slice_values = slice_vals;
                    self.vp.show_undeformed = rv.show_undeformed;
                    self.vp.deformation_scale = (rv.warp != 0.0).then_some(rv.warp);
                    self.vp.deformation_unscaled = rv.is_unscaled_eigenmode();
                    self.vp.boundary_mode = rv.boundary_display_mode();
                }
            }
        } else {
            let dim3 = self.doc.dim() == 3;
            self.vp.clip_axis = if dim3 { self.mesh_clip_axis } else { None };
            self.vp.clip_offset = self.mesh_clip_offset;
            self.vp.clip_invert = self.mesh_clip_invert;
            self.vp.surface_alpha = 1.0;
            self.vp.slice_mesh = if dim3 && self.mesh_clip_axis.is_some() {
                self.doc.mesh.clone()
            } else {
                None
            };
            self.vp.slice_values = None;
            self.vp.show_undeformed = false;
            self.vp.deformation_scale = None;
            self.vp.deformation_unscaled = false;
            self.vp.boundary_mode = crate::state::BoundaryDisplayMode::None;
        }

        let stale = if show_results {
            self.current.and_then(|i| self.stale_reason(i))
        } else {
            None
        };
        self.vp.mesh_gen = self.doc.mesh_gen;
        self.vp.slice_mesh_gen = self.doc.mesh_gen;
        let out = match (self.current, view) {
            (Some(i), Some(view)) if show_results => {
                let rv = &mut self.results[i];
                let values = rv.field_values();
                let range = rv.range();
                let warp = rv
                    .displacement()
                    .filter(|_| rv.warp != 0.0)
                    .map(|d| (d, rv.warp));
                let (title, unit) = if rv.sols.is_empty() {
                    (rv.name.clone(), String::new())
                } else {
                    let sol = rv.sol.min(rv.sols.len() - 1);
                    let nf = rv.sols[sol].fields.len();
                    if nf == 0 {
                        (rv.name.clone(), String::new())
                    } else {
                        let f = &rv.sols[sol].fields[rv.field.min(nf - 1)];
                        (f.name.clone(), f.unit.clone())
                    }
                };
                let rv = &self.results[i];
                self.vp.result_gen = rv.result_gen;
                self.vp.values_gen = rv.values_gen;
                self.vp.show(
                    ui,
                    Content::Field {
                        display: &rv.display,
                        view: &view,
                        values: &values,
                        range,
                        cmap,
                        unit: &unit,
                        title: &title,
                        warp: warp.as_ref().map(|(d, s)| (d.as_slice(), *s)),
                        show_edges,
                    },
                    false,
                    &ink,
                )
            }
            (_, Some(view)) => {
                let paint = self.region_paint(&view);
                self.vp.show(
                    ui,
                    Content::Mesh {
                        view: &view,
                        bc_colors: &bc_colors,
                        selected: &selected,
                        show_edges,
                        show_numbers,
                        paint: &paint,
                    },
                    picking,
                    &ink,
                )
            }
            _ => self.vp.show(ui, Content::Empty, false, &ink),
        };

        self.canvas_hover = CanvasHover {
            hovered_feature: self.geom_ui.hovered_feature.map(u64::from),
            selected_feature: self.geom_ui.selected_feature.map(u64::from),
            hovered_domain: self.vp.hover_domain,
            hovered_boundary: self.vp.hover_boundary,
            clicked_domain: self.vp.clicked_domain,
            clicked_boundary: self.geom_ui.clicked_boundary,
        };
        if let Some(dom_id) = self.vp.clicked_domain {
            if let Some(fid) = self.feature_for_domain(dom_id) {
                let fid32 = fid as u32;
                self.geom_ui.ext_selected_feature = Some(fid32);
                self.geom_ui.scroll_to_feature = Some(fid32);
            }
        }
        if let Some(err) = blocked_err {
            let ctx = ui.ctx().clone();
            let rect = out.rect.shrink(14.0);
            ui.scope_builder(egui::UiBuilder::new().max_rect(rect), |ui| {
                crate::kit::card(
                    ui,
                    crate::theme::card(&ctx),
                    crate::theme::danger(&ctx),
                    12,
                    |ui| {
                        ui.label(
                            RichText::new("Geometry / mesh error")
                                .strong()
                                .color(crate::theme::danger(&ctx)),
                        );
                        ui.label(err);
                    },
                );
            });
        } else if let Some(why) = stale {
            // on the plot itself, so a stale field is never read as current; the button to solve again is in the Results tab and its panel.
            // A small chip in the style of the trust chip (an amber ring and the word), not a filled amber band over the data; the reason is its tooltip (ADR 123)
            let ctx = ui.ctx().clone();
            let at = out.rect.left_top() + egui::vec2(10.0, 10.0);
            let galley = ui.painter().layout_no_wrap(
                "Stale".to_string(),
                egui::FontId::proportional(14.0),
                crate::theme::text(&ctx),
            );
            let rect = egui::Rect::from_min_size(
                at,
                egui::vec2(galley.size().x + 36.0, galley.size().y + 8.0),
            );
            ui.painter().rect(
                rect,
                4.0,
                crate::theme::card(&ctx),
                egui::Stroke::new(1.0, crate::theme::edge(&ctx)),
                egui::StrokeKind::Inside,
            );
            crate::kit::paint_glyph(
                ui,
                rect.left_center() + egui::vec2(14.0, 0.0),
                crate::kit::State::Waiting,
            );
            ui.painter().galley(
                rect.left_top() + egui::vec2(28.0, 4.0),
                galley,
                crate::theme::text(&ctx),
            );
            let _ = ui
                .interact(
                    rect,
                    egui::Id::unique("nyx-stale-chip"),
                    egui::Sense::hover(),
                )
                .on_hover_text(format!(
                    "Stale: {why}. Compute again to refresh this field."
                ));
        } else if show_results {
            // the trust state of the field on show (P6): a chip on the plot, in the colours of the window, so it reads on either canvas and does not
            // depend on the side panel being wide enough to show the same line
            if let Some(physics) = self
                .current
                .and_then(|i| self.results.get(i))
                .and_then(|r| r.physics.clone())
            {
                let v = self.validated_of(&physics);
                let state = crate::activity::validation_state(v.state);
                let ctx = ui.ctx().clone();
                let at = out.rect.left_top() + egui::vec2(10.0, 10.0);
                let galley = ui.painter().layout_no_wrap(
                    state.word().to_string(),
                    egui::FontId::proportional(14.0),
                    crate::theme::text(&ctx),
                );
                let rect = egui::Rect::from_min_size(
                    at,
                    egui::vec2(galley.size().x + 36.0, galley.size().y + 8.0),
                );
                ui.painter().rect(
                    rect,
                    4.0,
                    crate::theme::card(&ctx),
                    egui::Stroke::new(1.0, crate::theme::edge(&ctx)),
                    egui::StrokeKind::Inside,
                );
                crate::kit::paint_glyph(ui, rect.left_center() + egui::vec2(14.0, 0.0), state);
                ui.painter().galley(
                    rect.left_top() + egui::vec2(28.0, 4.0),
                    galley,
                    crate::theme::text(&ctx),
                );
            }
        }
        if let (Some(label), Some(i)) = (out.picked, self.picking) {
            if let Some(p) = self.picked.iter().position(|&l| l == label) {
                self.picked.remove(p);
            } else {
                self.picked.push(label);
                self.picked.sort();
            }
            self.suggestions = self
                .doc
                .model
                .as_ref()
                .map(|m| m.suggest(&self.picked))
                .unwrap_or_default();
            // the simplest selector that picks exactly this set becomes the condition's; otherwise the person chooses
            if let Some(first) = self.suggestions.first().cloned() {
                self.set_condition_on(i, &first);
            }
        }

        #[derive(Clone, Default)]
        struct VpCtxSnap {
            domain_id: Option<i32>,
            domain_name: Option<String>,
            boundary_id: Option<i32>,
            boundary_name: Option<String>,
            probe: Option<String>,
            is3d: bool,
        }

        let snap_id = egui::Id::unique("nyx_vp_ctx_snap");
        if out.secondary_clicked {
            let domain_id = self.vp.hover_domain;
            let domain_name = domain_id.and_then(|id| self.vp.domain_names.get(&id).cloned());
            let boundary_id = self.vp.hover_boundary;
            let boundary_name = boundary_id.and_then(|id| self.vp.boundary_names.get(&id).cloned());
            let snap = VpCtxSnap {
                domain_id,
                domain_name,
                boundary_id,
                boundary_name,
                probe: out.probe.clone(),
                is3d: out.is3d,
            };
            ui.ctx().data_mut(|d| d.insert_temp(snap_id, snap));
        }

        let vp_ctx = ui.ctx().clone();
        let vp_resp = out.response.clone();
        vp_resp.context_menu(|ui| {
            if self.vp.secondary_drag_dist > 4.0 {
                ui.close();
                return;
            }
            let snap = ui
                .ctx()
                .data(|d| d.get_temp::<VpCtxSnap>(snap_id))
                .unwrap_or_default();
            let mut jump: Option<Tab> = None;
            let mut park_req: Option<String> = None;
            let mut unpark_req: Option<String> = None;
            let mut fit_req = false;
            let mut zoom_factor: Option<f32> = None;
            let mut preset_req: Option<crate::viewport::ViewPreset> = None;
            let mut toggle_theme_req = false;
            let mut export_csv_req = false;

            if let Some(dom_id) = snap.domain_id {
                let raw_name = snap
                    .domain_name
                    .as_deref()
                    .filter(|s| !s.is_empty())
                    .map(str::to_string);
                let header = match &raw_name {
                    Some(n) => format!("Region: {n} (#{dom_id})"),
                    None => format!("Region #{dom_id}"),
                };
                ui.label(
                    RichText::new(header)
                        .size(12.0)
                        .color(crate::theme::muted(&vp_ctx)),
                );
                if ui.button("Assign material…").clicked() {
                    jump = Some(Tab::Materials);
                    ui.close();
                }
                if let Some(fid) = self.feature_for_domain(dom_id) {
                    if ui.button("Inspect in Geometry").clicked() {
                        let fid32 = fid as u32;
                        self.geom_ui.ext_selected_feature = Some(fid32);
                        self.geom_ui.scroll_to_feature = Some(fid32);
                        jump = Some(Tab::Geometry);
                        ui.close();
                    }
                }
                if let Some(base) = raw_name
                    .as_deref()
                    .map(|s| s.split('.').next().unwrap_or(s).to_string())
                {
                    let mat_regs = self.material_regions();
                    if mat_regs.iter().any(|(b, _)| b == &base) {
                        let parked = crate::calm::parked_region_names_app(self);
                        if parked.iter().any(|p| p == &base) {
                            if ui.button("Restore region").clicked() {
                                unpark_req = Some(base.clone());
                                ui.close();
                            }
                        } else if mat_regs.len().saturating_sub(parked.len()) >= 2
                            && ui.button("Park region").clicked()
                        {
                            park_req = Some(base.clone());
                            ui.close();
                        }
                    }
                }
                let copy_label = raw_name.unwrap_or_else(|| format!("#{dom_id}"));
                if ui.button("Copy region name").clicked() {
                    ui.ctx().copy_text(copy_label);
                    ui.close();
                }
                ui.separator();
            }

            if let Some(bid) = snap.boundary_id {
                let b_name = snap.boundary_name.as_deref().filter(|s| !s.is_empty());
                let header = match b_name {
                    Some(n) => format!("Boundary: {n} (#{bid})"),
                    None => format!("Boundary #{bid}"),
                };
                ui.label(
                    RichText::new(header)
                        .size(12.0)
                        .color(crate::theme::muted(&vp_ctx)),
                );
                if ui.button("Assign condition…").clicked() {
                    jump = Some(Tab::Physics);
                    ui.close();
                }
                let sel_text = b_name
                    .map(str::to_string)
                    .unwrap_or_else(|| format!("id({bid})"));
                if ui.button("Copy boundary selector").clicked() {
                    ui.ctx().copy_text(sel_text);
                    ui.close();
                }
                ui.separator();
            }

            if let Some(p) = &snap.probe {
                if ui.button("Copy probe value").clicked() {
                    ui.ctx().copy_text(p.clone());
                    ui.close();
                }
                ui.separator();
            }

            if ui.button("Show Regions").clicked() {
                self.show_results = false;
                self.show_edges = false;
                ui.close();
            }
            if ui.button("Show Mesh Edges").clicked() {
                self.show_results = false;
                self.show_edges = true;
                ui.close();
            }
            let has_res = !self.results.is_empty();
            if ui
                .add_enabled(has_res, egui::Button::new("Show Field Map"))
                .clicked()
            {
                self.show_results = true;
                ui.close();
            }
            ui.checkbox(&mut self.show_numbers, "Show boundary/region labels");
            ui.separator();
            if ui.button("Fit view").clicked() {
                fit_req = true;
                ui.close();
            }
            if ui.button("Zoom in").clicked() {
                zoom_factor = Some(1.25);
                ui.close();
            }
            if ui.button("Zoom out").clicked() {
                zoom_factor = Some(0.8);
                ui.close();
            }
            if snap.is3d || self.vp.cam.is3d {
                ui.menu_button("Camera view", |ui| {
                    if ui.button("Isometric").clicked() {
                        preset_req = Some(crate::viewport::ViewPreset::Iso);
                        ui.close();
                    }
                    if ui.button("Top (XY)").clicked() {
                        preset_req = Some(crate::viewport::ViewPreset::Top);
                        ui.close();
                    }
                    if ui.button("Front (XZ)").clicked() {
                        preset_req = Some(crate::viewport::ViewPreset::Front);
                        ui.close();
                    }
                    if ui.button("Right (YZ)").clicked() {
                        preset_req = Some(crate::viewport::ViewPreset::Right);
                        ui.close();
                    }
                });
            }
            ui.separator();
            if ui.button("Toggle Light / Dark look").clicked() {
                toggle_theme_req = true;
                ui.close();
            }
            if self.current.is_some() && ui.button("Export field CSV…").clicked() {
                export_csv_req = true;
                ui.close();
            }

            if let Some(t) = jump {
                self.tab = t;
                self.vp_jump_tab = Some(t);
            }
            if let Some(reg) = park_req {
                crate::calm::park_region_app(self, &reg);
            }
            if let Some(reg) = unpark_req {
                crate::calm::unpark_region_app(self, &reg);
            }
            if fit_req {
                self.vp.fit_bbox = None;
                self.vp.fit_token += 1;
            }
            if let Some(f) = zoom_factor {
                self.vp.zoom_by(f);
            }
            if let Some(p) = preset_req {
                self.vp.set_view_preset(p);
            }
            if toggle_theme_req {
                self.toggle_theme_mode(&vp_ctx);
            }
            if export_csv_req {
                self.export_csv();
            }
        });
    }

    /// Sets the selector of condition `i` of the active physics (an edit of the problem through `set_problem`).
    pub fn set_condition_on(&mut self, i: usize, on: &str) {
        let Some(active) = self.active() else { return };
        let Some(mut spec) = self.engine.project().spec(&active).cloned() else {
            return;
        };
        if let Some(bc) = spec.bcs.get_mut(i) {
            bc.on = on.to_string();
            self.set_problem(&active, &spec);
        }
    }

    /// Replaces the problem of a physics by `spec` (the Physics and Study tabs edit a copy and hand it back here).
    pub fn set_problem(&mut self, physics: &str, spec: &nyx_engine::facade::physics::ProblemSpec) {
        match self.engine.set_problem_typed(physics, spec.clone()) {
            Ok(()) => {
                self.edit_revision = self.edit_revision.wrapping_add(1);
                self.rules_dirty = true;
            }
            Err(e) => {
                self.set_error(format!("set_problem: {e}"));
            }
        }
    }

    fn handle_zoom_shortcuts(&mut self, ctx: &egui::Context) {
        let (mut zoom_in, mut zoom_out, mut zoom_reset) = (false, false, false);
        ctx.input_mut(|i| {
            i.events.retain(|e| {
                if let egui::Event::Key {
                    key,
                    pressed: true,
                    modifiers,
                    ..
                } = e
                {
                    if modifiers.command && !modifiers.alt {
                        match key {
                            egui::Key::Plus | egui::Key::Equals => {
                                zoom_in = true;
                                return false;
                            }
                            egui::Key::Minus => {
                                zoom_out = true;
                                return false;
                            }
                            egui::Key::Num0 => {
                                zoom_reset = true;
                                return false;
                            }
                            _ => {}
                        }
                    }
                }
                true
            });
        });
        if zoom_reset {
            self.reset_user_zoom(ctx);
        } else if zoom_in {
            self.step_user_zoom(ctx, 1.1);
        } else if zoom_out {
            self.step_user_zoom(ctx, 1.0 / 1.1);
        }
    }

    /// Requests a repaint immediately on pointer button events and triggers a multi-frame repaint burst after surface state transitions (WSLg only).
    pub(crate) fn track_surface_and_pointer(&mut self, ctx: &egui::Context, advance_burst: bool) {
        if let Some(mon_sz) = ctx.input(|i| i.viewport().monitor_size) {
            let native = ctx.native_pixels_per_point().unwrap_or(1.0);
            let next_phys = (
                (mon_sz.x * native).round().max(1.0) as u32,
                (mon_sz.y * native).round().max(1.0) as u32,
                native,
            );
            if self.shell.display_phys != Some(next_phys) {
                self.shell.display_phys = Some(next_phys);
                self.sync_look(ctx);
            }
        }
        if !self.is_wslg {
            return;
        }
        if ctx.input(|i| {
            i.events
                .iter()
                .any(|e| matches!(e, egui::Event::PointerButton { .. }))
        }) {
            ctx.request_repaint();
        }
        let (inner_rect, maximized) = ctx.input(|i| {
            let vp = i.viewport();
            (vp.inner_rect, vp.maximized)
        });
        let ppp = ctx.pixels_per_point();
        let dark = crate::theme::is_dark(ctx);
        let surface_changed = (self.last_inner_rect.is_some()
            && inner_rect.is_some()
            && self.last_inner_rect != inner_rect)
            || (self.last_maximized.is_some()
                && maximized.is_some()
                && self.last_maximized != maximized)
            || self.last_ppp.is_some_and(|p| (p - ppp).abs() > 1e-4)
            || self.last_dark.is_some_and(|d| d != dark);
        if let Some(r) = inner_rect {
            self.last_inner_rect = Some(r);
        }
        if maximized.is_some() {
            self.last_maximized = maximized;
        }
        self.last_ppp = Some(ppp);
        self.last_dark = Some(dark);
        if surface_changed {
            self.repaint_burst = self.repaint_burst.max(4);
        }
        if self.repaint_burst > 0 {
            if advance_burst {
                self.repaint_burst -= 1;
            }
            ctx.request_repaint();
        }
    }

    pub(crate) fn logic_tick(&mut self, ctx: &egui::Context) {
        self.track_surface_and_pointer(ctx, false);
        self.handle_zoom_shortcuts(ctx);
        crate::spans::span("poll", || self.poll());
        crate::spans::span("run_queued", || self.run_queued());
        if self.rules_dirty {
            crate::spans::span("sync_rules", || self.sync_rules());
        }
        let c = ctx.clone();
        crate::spans::span("script", || self.script_step(&c));
        let dropped: Vec<PathBuf> = ctx.input(|i| {
            i.raw
                .dropped_files
                .iter()
                .map(|f| f.path().to_path_buf())
                .collect()
        });
        if let Some(p) = dropped.into_iter().next() {
            self.open_path(p);
        }
        self.handle_global_shortcuts(ctx);
    }

    pub(crate) fn handle_global_shortcuts(&mut self, ctx: &egui::Context) {
        let wants_kb = ctx.egui_wants_keyboard_input();
        let top_ephemeral = crate::commands::has_active_callout(ctx)
            || crate::commands::is_vernier_open(ctx)
            || crate::kit::has_open_row_tray(ctx);
        let modal_owns_esc = self.show_queue
            || self.shell.sheet != crate::shell::Sheet::None
            || self.shell.confirm_cancel
            || self.nys.confirm_destructive.is_some();
        let dock_owns_esc = self.nys.open && self.picking.is_none() && self.busy.is_none();
        let capture_esc = top_ephemeral || (!modal_owns_esc && !dock_owns_esc);
        let (
            f5,
            f1,
            f6_next,
            f6_prev,
            esc,
            ctrl_shift_r,
            alt1,
            alt2,
            alt3,
            alt4,
            alt5,
            alt6,
            alt7,
            alt_o,
            alt_s,
            ctrl_b,
            ctrl_shift_l,
            ctrl_m,
        ) = ctx.input_mut(|i| {
            (
                i.consume_key(egui::Modifiers::NONE, egui::Key::F5),
                !wants_kb && i.consume_key(egui::Modifiers::NONE, egui::Key::F1),
                i.consume_key(egui::Modifiers::NONE, egui::Key::F6),
                i.consume_key(egui::Modifiers::SHIFT, egui::Key::F6),
                capture_esc && i.consume_key(egui::Modifiers::NONE, egui::Key::Escape),
                i.consume_key(
                    egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
                    egui::Key::R,
                ),
                i.consume_key(egui::Modifiers::ALT, egui::Key::Num1),
                i.consume_key(egui::Modifiers::ALT, egui::Key::Num2),
                i.consume_key(egui::Modifiers::ALT, egui::Key::Num3),
                i.consume_key(egui::Modifiers::ALT, egui::Key::Num4),
                i.consume_key(egui::Modifiers::ALT, egui::Key::Num5),
                i.consume_key(egui::Modifiers::ALT, egui::Key::Num6),
                i.consume_key(egui::Modifiers::ALT, egui::Key::Num7),
                i.consume_key(egui::Modifiers::ALT, egui::Key::O),
                i.consume_key(egui::Modifiers::ALT, egui::Key::S),
                !wants_kb && i.consume_key(egui::Modifiers::COMMAND, egui::Key::B),
                !wants_kb
                    && i.consume_key(
                        egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
                        egui::Key::L,
                    ),
                !wants_kb && i.consume_key(egui::Modifiers::COMMAND, egui::Key::M),
            )
        });
        if f5 {
            self.shell_compute();
        }
        if f1 {
            crate::commands::toggle_vernier(ctx);
        }
        if f6_prev {
            crate::commands::cycle_landmark(ctx, true);
        } else if f6_next {
            crate::commands::cycle_landmark(ctx, false);
        }
        if ctrl_shift_r {
            self.toggle_nys_script();
        }
        for (pressed, act) in [
            (alt1, crate::menu::Act::ShowGeometry),
            (alt2, crate::menu::Act::ShowMaterials),
            (alt3, crate::menu::Act::ShowPhysics),
            (alt4, crate::menu::Act::ShowStudy),
            (alt5, crate::menu::Act::ShowResults),
            (alt6, crate::menu::Act::ShowSweep),
            (alt7, crate::menu::Act::ShowRuns),
            (alt_o, crate::menu::Act::ToggleOverview),
            (alt_s, crate::menu::Act::ToggleSplitResults),
            (ctrl_b, crate::menu::Act::ToggleDrawerTuck),
            (ctrl_shift_l, crate::menu::Act::ToggleTheme),
            (ctrl_m, crate::menu::Act::BuildMesh),
        ] {
            if pressed {
                self.do_act(ctx, act);
            }
        }
        if esc {
            self.handle_escape(ctx);
        }
    }

    pub(crate) fn handle_escape(&mut self, ctx: &egui::Context) {
        if crate::commands::dismiss_callout(ctx) || crate::commands::close_vernier(ctx) {
            return;
        }
        if crate::kit::close_row_tray(ctx) {
            return;
        }
        let modal_owns_esc = self.show_queue
            || self.shell.sheet != crate::shell::Sheet::None
            || self.shell.confirm_cancel
            || self.nys.confirm_destructive.is_some();
        if modal_owns_esc {
            return;
        }
        let picker_owns_esc = !self.nys.open && self.active_picker().is_open();
        let floating_owns_esc = !self.nys.open
            && matches!(
                &self.shell.page,
                crate::shell::Page::Workflow(id)
                    if self.shell.open.get(id).is_some_and(|w| w.subcard.is_some() || w.overview_open)
            );
        if self.picking.is_some() {
            self.picking = None;
            self.picked.clear();
            self.suggestions.clear();
        } else if picker_owns_esc {
            self.active_picker_mut().pop_or_close(ctx);
            if let crate::shell::Page::Workflow(ref id) = self.shell.page.clone() {
                let open_now =
                    self.active_picker().open == Some(crate::picker::PickerKind::Overview);
                if let Some(w) = self.shell.open.get_mut(id) {
                    w.overview_open = open_now;
                }
            }
        } else if floating_owns_esc {
            if let crate::shell::Page::Workflow(ref id) = self.shell.page.clone() {
                if let Some(w) = self.shell.open.get_mut(id) {
                    if w.subcard.is_some() {
                        w.subcard = None;
                    } else {
                        w.overview_open = false;
                    }
                }
            }
        } else if self.busy.is_some() {
            if self.shell.active() {
                // Esc never cancels silently in the shell: it asks first, unless a dialog/sheet/queue/callout/tray already owns Esc
                if !self.cancel_requested() {
                    self.shell.confirm_cancel = true;
                }
            } else if !self.cancel_requested() {
                self.cancel_job();
            }
        }
    }

    pub(crate) fn draw_ui(&mut self, ui: &mut egui::Ui) {
        let t_ui = Instant::now();
        self.track_surface_and_pointer(ui.ctx(), true);
        self.sync_look(ui.ctx());
        self.handle_zoom_shortcuts(ui.ctx());
        crate::commands::begin_frame(ui.ctx());
        ui.ctx()
            .layer_painter(egui::LayerId::background())
            .rect_filled(ui.ctx().content_rect(), 0.0, crate::theme::page(ui.ctx()));
        crate::spans::span("queue_panel", || self.queue_panel(ui.ctx()));
        if self.shell.active() {
            if !self.shell.has_native_menu() {
                egui::Panel::top("shell_menubar").show(ui, |ui| self.bar_ui(ui));
            }
            crate::spans::span("shell_ui", || self.shell_ui(ui));
            if self.shell.sheet != crate::shell::Sheet::Palette {
                crate::commands::set_spotlight(ui.ctx(), None);
            }
            crate::commands::render_spotlight(ui.ctx());
            crate::commands::render_vernier_legend(ui.ctx());
            crate::commands::render_callout(ui.ctx());
            let cur_tab = match &self.shell.page {
                crate::shell::Page::Workflow(id) => {
                    self.shell.open.get(id).map(|w| w.tab).unwrap_or(self.tab)
                }
                _ => self.last_signal_tab,
            };
            if cur_tab != self.last_signal_tab {
                self.last_signal_tab = cur_tab;
                self.session_signals.record_tab_switch();
            }
            let ui_ms = t_ui.elapsed().as_secs_f64() * 1e3;
            if ui_ms > 33.0 {
                self.session_signals.record_slow_frame();
            }
            self.frame_csv(ui_ms, f64::NAN);
            return;
        }
        if self.nys.open || self.shell.sheet != crate::shell::Sheet::None {
            self.sheets_ui(ui.ctx());
        }
        if ui.input(|i| i.modifiers.command && i.key_pressed(egui::Key::N)) {
            self.new_dialog = Some(NewDialog {
                physics: self.active().unwrap_or_else(|| "dfs".into()),
                three_d: false,
            });
        }
        if ui.input(|i| i.modifiers.command && i.key_pressed(egui::Key::O)) {
            self.open_dialog();
        }
        if ui.input(|i| i.modifiers.command && i.key_pressed(egui::Key::S)) {
            self.save_project(false);
        }
        egui::Panel::top("menu").show(ui, |ui| self.menu_bar(ui));
        egui::Panel::top("toolbar").show(ui, |ui| {
            ui.add_space(2.0);
            self.toolbar(ui);
            ui.add_space(2.0);
        });
        egui::Panel::bottom("status").show(ui, |ui| self.status_bar(ui));
        let insp_resp = egui::Panel::left("inspector")
            .default_size(400.0)
            .size_range(320.0..=700.0)
            .resizable(true)
            .show(ui, |ui| self.inspector(ui));
        let post_avail = ui.available_width();
        let classic_anchor = egui::pos2(
            insp_resp.response.rect.right(),
            insp_resp.response.rect.top(),
        );
        crate::picker::render_docked_panel(self, ui, None, true, post_avail);
        if self.bottom_open && self.show_results && self.has_bottom_results_plot() {
            egui::Panel::bottom("results_panel")
                .default_size(190.0)
                .resizable(true)
                .show(ui, |ui| self.results_panel(ui));
        }
        self.new_dialog_ui(ui.ctx());
        let t_vp = Instant::now();
        egui::CentralPanel::default()
            .frame(egui::Frame::NONE)
            .show(ui, |ui| self.viewport_ui(ui));
        crate::picker::render_floating_area(self, ui.ctx(), None, classic_anchor, true, post_avail);
        if self.shell.sheet != crate::shell::Sheet::Palette {
            crate::commands::set_spotlight(ui.ctx(), None);
        }
        crate::commands::render_spotlight(ui.ctx());
        crate::commands::render_vernier_legend(ui.ctx());
        crate::commands::render_callout(ui.ctx());
        if self.tab != self.last_signal_tab {
            self.last_signal_tab = self.tab;
            self.session_signals.record_tab_switch();
        }
        let ui_ms = t_ui.elapsed().as_secs_f64() * 1e3;
        if ui_ms > 33.0 {
            self.session_signals.record_slow_frame();
        }
        if std::env::var_os("NYX_FRAME_LOG").is_some() {
            // diagnostics: time (s, wrapping every 1000) of the frame, our own layout and drawing code, whole viewport, state
            let now = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_secs_f64() % 1000.0)
                .unwrap_or(0.0);
            eprintln!(
                "FRAME t={now:.3} ui_ms={ui_ms:.2} viewport_ms={:.2} busy={} show_results={}",
                t_vp.elapsed().as_secs_f64() * 1e3,
                self.busy.is_some(),
                self.show_results
            );
            self.frame_csv(ui_ms, t_vp.elapsed().as_secs_f64() * 1e3);
        }
    }
}

/// Shortens `path` by substituting `$HOME` / `%USERPROFILE%` with `~` and truncating long middle segments.
pub(crate) fn shorten_home_path(path: &std::path::Path) -> String {
    let home = std::env::var_os("HOME")
        .filter(|v| !v.is_empty())
        .or_else(|| std::env::var_os("USERPROFILE").filter(|v| !v.is_empty()))
        .map(PathBuf::from);
    let mut s = if let Some(h) = home {
        if let Ok(rel) = path.strip_prefix(&h) {
            if rel.as_os_str().is_empty() {
                "~".to_string()
            } else {
                format!("~{}{}", std::path::MAIN_SEPARATOR, rel.display())
            }
        } else {
            path.display().to_string()
        }
    } else {
        path.display().to_string()
    };
    const MAX_CHARS: usize = 46;
    let count = s.chars().count();
    if count > MAX_CHARS {
        let head: String = s.chars().take(12).collect();
        let tail: String = s
            .chars()
            .skip(count.saturating_sub(MAX_CHARS - 13))
            .collect();
        s = format!("{head}…{tail}");
    }
    s
}

impl eframe::App for App {
    fn clear_color(&self, visuals: &egui::Visuals) -> [f32; 4] {
        crate::theme::page_for_dark(visuals.dark_mode).to_normalized_gamma_f32()
    }

    fn logic(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.logic_tick(ctx);
    }

    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        self.draw_ui(ui);
    }
}

fn configure_worker_engine(engine: &mut Engine, root: &std::path::Path) {
    engine.set_self_as_worker(true);
    // what solves cost on this machine is learned in the workspace folder, for the memory estimates of later solves (ADR 86)
    engine.set_history_file(&root.join("solve_history.jsonl"));
    // the queue of the workspace is shared with the MCP server and `nyx queue`; closing the window leaves its items running (Q3, ADR 95)
    engine.set_shared_queue(root, true);
}

/// Serializes every field of [`MeshSettings`] for `Engine::call("set_mesh", ...)`.
/// The exhaustive destructure guarantees new `MeshSettings` fields cannot be silently dropped.
fn mesh_settings_args(m: &MeshSettings) -> Value {
    let MeshSettings {
        h,
        sweep,
        sweep_axis,
        adapt_scale,
        physics_sizing,
        points_per_wavelength,
        pml_mode,
        structured_pml,
        max_dev,
        curved,
        geom_order,
        gap_cells,
        z_coarsen,
        adapt_grade,
        adapt_max_cells,
        max_cells,
        dz_min,
        max_z_slabs,
        z_growth_ratio,
        max_steiner_multiplier,
        strict_mesh,
        singular_edges,
        quarter_point_xi,
        corner_grading,
        edge_grading,
        target_tol,
        adapt_passes,
        adapt_rel_tol,
        adapt_growth,
        adapt_goal,
        retain_amr_data,
        active_domains,
        exclude_domains,
        allow_inactive_materials,
        allow_inactive_holes,
        boundary_layers,
        first_layer,
        growth_ratio,
    } = m;
    json!({
        "h": h,
        "sweep": sweep,
        "sweep_axis": sweep_axis,
        "adapt_scale": adapt_scale,
        "physics_sizing": physics_sizing,
        "points_per_wavelength": points_per_wavelength,
        "pml_mode": pml_mode,
        "structured_pml": structured_pml,
        "max_dev": max_dev,
        "curved": curved,
        "geom_order": geom_order,
        "gap_cells": gap_cells,
        "z_coarsen": z_coarsen,
        "adapt_grade": adapt_grade,
        "adapt_max_cells": adapt_max_cells,
        "max_cells": max_cells,
        "dz_min": dz_min,
        "max_z_slabs": max_z_slabs,
        "z_growth_ratio": z_growth_ratio,
        "max_steiner_multiplier": max_steiner_multiplier,
        "strict_mesh": strict_mesh,
        "singular_edges": singular_edges,
        "quarter_point_xi": quarter_point_xi,
        "corner_grading": corner_grading,
        "edge_grading": edge_grading,
        "target_tol": target_tol,
        "adapt_passes": adapt_passes,
        "adapt_rel_tol": adapt_rel_tol,
        "adapt_growth": adapt_growth,
        "adapt_goal": adapt_goal,
        "retain_amr_data": retain_amr_data,
        "active_domains": active_domains,
        "exclude_domains": exclude_domains,
        "allow_inactive_materials": allow_inactive_materials,
        "allow_inactive_holes": allow_inactive_holes,
        "boundary_layers": boundary_layers,
        "first_layer": first_layer,
        "growth_ratio": growth_ratio,
    })
}

#[cfg(test)]
#[path = "app_tests/mod.rs"]
mod tests;
