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
use nyx_engine::facade::store::flow::{LockInfo, WorkflowLock};
use nyx_engine::facade::store::runs::{RunPatch, RunRecord, RunStatus};
use nyx_engine::facade::store::util::{hash_bytes, now_secs};
use nyx_engine::facade::store::{Entry, Settings, WorkflowDir, Workspace};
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
    Blank {
        physics: String,
        three_d: bool,
    },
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
    /// opt-in two-tier feedback collector
    Feedback,
}

/// CTA state shown under scatter plots when clicking a point whose stored fields are absent (e.g. 3D sweep point).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PreviewMissCta {
    pub label: String,
    pub run_id: Option<String>,
    pub sweep: Option<(u64, usize)>,
    pub mode_idx: usize,
}

/// The workflow tab state (`K2`).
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
    pub read_only: bool,
    pub lock_holder: Option<LockInfo>,
    pub workflow_lock: Option<WorkflowLock>,
    pub undo: HashMap<String, Vec<String>>,
    pub redo: HashMap<String, Vec<String>>,
    pub undo_head: Option<String>,
    pub undo_head_key: Option<String>,
    /// Nyx v0.5 calm instrument shell state (`calm.rs`)
    pub drawer_open: bool,
    pub drawer_tucked: bool,
    pub overview_open: bool,
    pub overview_pos: Option<egui::Pos2>,
    pub subcard: Option<crate::calm::SubCard>,
    pub subcard_pos: Option<egui::Pos2>,
    pub split_results: bool,
    pub parked_regions: BTreeSet<String>,
    pub run_sweep_map: HashMap<String, (u64, usize)>,
    pub preview_miss_cta: Option<PreviewMissCta>,
    pub picker: crate::picker::PickerState,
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
            read_only: false,
            lock_holder: None,
            workflow_lock: None,
            undo: HashMap::new(),
            redo: HashMap::new(),
            undo_head: None,
            undo_head_key: None,
            drawer_open: true,
            drawer_tucked: false,
            overview_open: false,
            overview_pos: None,
            subcard: None,
            subcard_pos: None,
            split_results: false,
            parked_regions: BTreeSet::new(),
            run_sweep_map: HashMap::new(),
            preview_miss_cta: None,
            picker: Default::default(),
        }
    }

    pub fn title(&self) -> String {
        match &self.dir {
            Some(d) => d.wf.title.clone(),
            None => {
                if self.draft_title.trim().is_empty() {
                    "New workflow".into()
                } else {
                    self.draft_title.clone()
                }
            }
        }
    }

    pub fn reload_runs(&mut self) {
        if let Some(d) = &self.dir {
            let (r, bad) = d.runs(&self.exp);
            self.runs = r;
            self.runs_bad = bad;
            self.selected
                .retain(|s| self.runs.iter().any(|r| &r.id == s));
            self.run_sweep_map
                .retain(|rid, _| self.runs.iter().any(|r| &r.id == rid));
        } else {
            self.runs.clear();
            self.run_sweep_map.clear();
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
    Record {
        rc: RunCtx,
        result: std::sync::Arc<nyx_engine::facade::physics::SolveResult>,
        job_log: Vec<String>,
    },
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
        NewState {
            title: String::new(),
            template: 0,
            physics: "ems".into(),
            three_d: false,
            all_examples: false,
        }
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
    pub prev_page: Option<Page>,
    pub zoom_toast: Option<(String, Instant)>,
    pub undo_toast: Option<(String, Instant)>,
    pub tab_menu_q: String,
    pub tabbar_bottom_y: f32,
    pub last_lock_heartbeat: Instant,
    pub last_open_req_poll: Instant,
    pub workspace_changed_notice: Option<String>,
    pub workspace_error: Option<String>,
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
            prev_page: None,
            zoom_toast: None,
            undo_toast: None,
            tab_menu_q: String::new(),
            tabbar_bottom_y: 78.0,
            last_lock_heartbeat: Instant::now(),
            last_open_req_poll: Instant::now() - Duration::from_secs(5),
            workspace_changed_notice: None,
            workspace_error: None,
        }
    }

    pub fn active(&self) -> bool {
        self.ws.is_some() && !self.classic
    }

    /// Whether a native OS menu bar is active on this window.
    pub fn has_native_menu(&self) -> bool {
        #[cfg(windows)]
        {
            self.native_menu.is_some()
        }
        #[cfg(not(windows))]
        {
            let _ = self;
            false
        }
    }

    pub fn settings(&self) -> Settings {
        self.ws
            .as_ref()
            .map(|w| w.settings.clone())
            .unwrap_or_default()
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
        display_phys
            .map(|(w, h, p)| auto_scale_for_display(w, h, p))
            .unwrap_or(1.0)
    });
    let z = if saved_zoom.is_finite() && saved_zoom > 0.0 {
        saved_zoom.clamp(0.5, 3.0)
    } else {
        1.0
    };
    (base, (base * z).clamp(0.5, 3.0))
}

/// Converts a requested logical `[width, height]` and minimum size into clamped winit inner dimensions + maximize hint.
pub fn compute_startup_window_size(
    req_logical: [f32; 2],
    min_logical: [f32; 2],
    scale: f32,
    mon_logical: Option<[f32; 2]>,
) -> ([f32; 2], [f32; 2], bool) {
    let s = if scale.is_finite() && scale > 0.0 {
        scale.clamp(0.5, 3.0)
    } else {
        1.0
    };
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

/// Expands the fallback window size to ~85% of the monitor's logical bounds so restored windows fill modern desktops cleanly.
pub fn default_restored_window_size(
    req_logical: [f32; 2],
    mon_logical: Option<[f32; 2]>,
) -> [f32; 2] {
    let Some([mw, mh]) = mon_logical else {
        return req_logical;
    };
    let usable_w = (mw - 16.0).max(320.0);
    let usable_h = (mh - 48.0).max(240.0);
    let target_w = (mw * 0.85).max(req_logical[0]).min(usable_w);
    let target_h = (mh * 0.85).max(req_logical[1]).min(usable_h);
    [target_w, target_h]
}

pub(crate) fn current_binary_origin() -> (Option<PathBuf>, nyx_connect::installs::BinaryOrigin) {
    let exe = std::env::current_exe().ok();
    let home = if cfg!(windows) {
        std::env::var_os("USERPROFILE").or_else(|| std::env::var_os("HOME"))
    } else {
        std::env::var_os("HOME").or_else(|| std::env::var_os("USERPROFILE"))
    }
    .filter(|v| !v.is_empty())
    .map(PathBuf::from);
    let cargo_home = std::env::var_os("CARGO_HOME")
        .filter(|v| !v.is_empty())
        .map(PathBuf::from);
    let origin = exe
        .as_deref()
        .map(|p| {
            nyx_connect::installs::classify_current_exe(p, home.as_deref(), cargo_home.as_deref())
        })
        .unwrap_or(nyx_connect::installs::BinaryOrigin::Other);
    (exe, origin)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IncomingOpenRequest {
    pub path: Option<PathBuf>,
    pub mismatch_exe: Option<String>,
}

pub(crate) fn consume_incoming_request(root: &std::path::Path) -> Option<IncomingOpenRequest> {
    let req_path = root.join("open-request.json");
    let bytes = nyx_engine::path_guard::read_verified_private_file(&req_path, 64 * 1024).ok()?;
    let text = String::from_utf8(bytes).ok()?;
    let _ = std::fs::remove_file(&req_path);
    let v: serde_json::Value = serde_json::from_str(&text).ok()?;
    let path = v
        .get("path")
        .and_then(|s| s.as_str())
        .filter(|s| !s.is_empty() && !s.bytes().any(|b| b < 0x20 || b == 0x7f))
        .map(PathBuf::from);
    let mismatch_exe = v
        .get("mismatch_exe")
        .and_then(|s| s.as_str())
        .filter(|s| !s.is_empty() && !s.bytes().any(|b| b < 0x20 || b == 0x7f))
        .map(str::to_string);
    if path.is_none() && mismatch_exe.is_none() {
        return None;
    }
    Some(IncomingOpenRequest { path, mismatch_exe })
}

#[allow(dead_code)]
pub(crate) fn consume_open_request(root: &std::path::Path) -> Option<PathBuf> {
    consume_incoming_request(root).and_then(|r| r.path)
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
        let msg = if self.shell.ws.is_some() {
            format!(
                "Zoom {:.0}% (Automatic base {:.0}%)",
                next * 100.0,
                self.shell.base_scale * 100.0
            )
        } else {
            format!("Zoom {:.0}%", next * 100.0)
        };
        self.shell.zoom_toast = Some((msg, Instant::now()));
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
        let msg = if self.shell.ws.is_some() {
            format!(
                "Zoom {:.0}% (Automatic base {:.0}%)",
                next * 100.0,
                self.shell.base_scale * 100.0
            )
        } else {
            format!("Zoom {:.0}%", next * 100.0)
        };
        self.shell.zoom_toast = Some((msg, Instant::now()));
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
                self.compute_ui.refresh();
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
            Err(e) => self.set_error(format!(
                "Workspace {}: {e}; using the classic layout",
                root.display()
            )),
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
            ws.settings.open_tabs = self
                .shell
                .tabs
                .iter()
                .filter(|t| self.shell.open.get(*t).is_some_and(|o| o.dir.is_some()))
                .cloned()
                .collect();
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
        let Page::Workflow(ref wid) = self.shell.page else {
            return None;
        };
        self.shell
            .open
            .get(wid)
            .and_then(|w| w.load_error.as_deref())
    }

    /// Clears the live model, results, and editing buffers so a failed load never shows a stale workflow's geometry or results.
    pub fn clear_live_model(&mut self) {
        self.shell.loaded = None;
        self.shell.live_run = None;
        self.live_preview_backup = None;
        self.engine.set_project(nyx_engine::Project::new("", 2));
        self.doc = crate::state::Doc::default();
        self.results.clear();
        self.current = None;
        self.show_results = false;
        self.geom_edit = self.engine.project().geometry.clone();
        self.mesh_edit = self.engine.project().mesh.clone();
        self.edit_revision = self.edit_revision.wrapping_add(1);
        self.undo_last_checked = None;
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
        self.solved_projects.clear();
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
            let restored = self
                .shell
                .open
                .get(next_id)
                .map(|w| w.nys.clone())
                .unwrap_or_default();
            self.nys.apply_tab_state(restored);
            self.shell.nys_owner = Some(next_id.to_string());
        } else {
            self.nys.apply_tab_state(Default::default());
            self.shell.nys_owner = None;
        }
    }

    pub fn inspector_width_saved(&self) -> Option<f32> {
        self.shell
            .ws
            .as_ref()
            .and_then(|ws| ws.settings.inspector_width)
    }

    pub fn save_inspector_width(&mut self, width: Option<f32>) {
        if let Some(ws) = &mut self.shell.ws {
            if ws.settings.inspector_width != width {
                ws.settings.inspector_width = width;
                let _ = ws.save_settings();
            }
        }
    }

    /// Loads stored fields (`blobs/<rid>.h5`) for run `rid` of workflow `wid`/`eid` into the open workflow tab.
    pub fn load_run_results(&mut self, wid: &str, eid: &str, rid: &str) {
        if self.refuse_while_busy() {
            return;
        }
        let Some(w) = self.shell.open.get(wid) else {
            return;
        };
        let Some(d) = &w.dir else { return };
        let exp_dir = d.root.join(eid);
        let mut h5_path = d.blob_h5(rid);
        if let Some(r) = w.runs.iter().find(|r| r.id == rid) {
            if let Some(art) = r
                .artifacts
                .iter()
                .find(|a| a.kind == "result" || a.path.ends_with(".h5"))
            {
                let p_root = d.root.join(&art.path);
                let p_exp = exp_dir.join(&art.path);
                if p_root.exists() {
                    h5_path = p_root;
                } else if p_exp.exists() {
                    h5_path = p_exp;
                }
            }
        }
        if !h5_path.exists() {
            self.status = format!("Run {rid} has recorded scalars only — no HDF5 fields were saved; press Compute to generate fields.");
            return;
        }
        match self
            .engine
            .start_open_results(h5_path.to_str().unwrap_or_default())
        {
            Ok(job) => {
                self.shell.opening_run = Some((wid.to_string(), eid.to_string(), rid.to_string()));
                self.started(
                    job,
                    crate::app::JobKind::Open,
                    format!("Loading {rid}"),
                    true,
                );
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
                .and_then(|id| {
                    list.iter()
                        .find(|s| s.get("physics").and_then(|x| x.as_str()) == Some(id))
                })
                .or_else(|| list.first())
        });
        let Some(s) = spec else {
            return (active.map(str::to_string), None);
        };
        let phys = s
            .get("physics")
            .and_then(|x| x.as_str())
            .map(str::to_string);
        let study = s
            .get("study")
            .and_then(|st| st.get("kind"))
            .and_then(|x| x.as_str())
            .map(str::to_string);
        (phys, study)
    }

    /// The engine has a new project (opened, or made): the window takes over its geometry and settings and meshes it.
    fn adopt_project(&mut self) {
        self.live_preview_backup = None;
        self.doc = crate::state::Doc::default();
        self.results.clear();
        self.current = None;
        self.show_results = false;
        self.convergence = None;
        self.study_params_cache.clear();
        self.solved_projects.clear();
        self.geom_ui = Default::default();
        self.adopt();
        self.project_path = None;
        self.rebuild_mesh();
        self.tab = crate::state::Tab::Geometry;
        self.last_signal_tab = self.tab;
    }

    /// Stores the live project in its workflow when it changed (called about once a second, and before anything that replaces it).
    pub fn flush(&mut self) {
        let Some((wid, eid)) = self.shell.loaded.clone() else {
            return;
        };
        if self
            .shell
            .open
            .get(&wid)
            .is_some_and(|w| w.load_error.is_some() || w.read_only)
        {
            return;
        }
        let Ok(spec) = self.spec_json() else { return };
        let h = spec_key(&spec);
        let cache_snap = self.study_params_cache.clone();
        let Some(w) = self.shell.open.get_mut(&wid) else {
            return;
        };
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
        let Some(w) = self.shell.open.get_mut(&wid) else {
            return;
        };
        if let Some(d) = &mut w.dir {
            match d.commit_spec(&eid, &spec) {
                Ok(_) => {
                    w.last_hash = h;
                    w.saved_at = Some(Instant::now());
                }
                Err(e) => {
                    if e.contains("modified on disk") {
                        // Preserve in-memory edits and surface the conflict once without repeatedly failing every tick.
                        w.draft_spec = spec;
                        w.last_hash = h;
                        self.set_error(format!("Save conflict: workflow.json changed on disk (your edits stay in memory; Reload or Take over before saving): {e}"));
                    } else {
                        self.set_error(format!("Could not save the workflow: {e}"));
                    }
                }
            }
        }
        self.refresh_entries();
    }

    pub fn persist_draft(&mut self, wid: &str, spec: &str) -> Result<(), String> {
        let Some(root) = self.shell.ws.as_ref().map(|w| w.root.clone()) else {
            return Err("no workspace".into());
        };
        let Some(w) = self.shell.open.get_mut(wid) else {
            return Err("no such workflow".into());
        };
        if w.read_only {
            return Err("workflow is read-only".into());
        }
        let title = if w.draft_title.trim().is_empty() {
            "Untitled workflow".to_string()
        } else {
            w.draft_title.trim().to_string()
        };
        // the very first version is the spec the draft started from; this change is then committed on top of it
        let first = if w.spec0.is_empty() {
            spec.to_string()
        } else {
            w.spec0.clone()
        };
        match WorkflowDir::create_with(
            &root,
            Some(wid),
            &title,
            "gui",
            &first,
            nyx_engine::store_link::card_of,
        ) {
            Ok(mut d) => {
                if !w.tags.is_empty() {
                    let _ = d.set_tags(w.tags.clone());
                }
                if !w.notes.is_empty() {
                    let _ = d.set_notes(&w.notes);
                }
                if let Ok(Ok(lock)) = WorkflowLock::acquire(&d.root) {
                    w.workflow_lock = Some(lock);
                    w.read_only = false;
                    w.lock_holder = None;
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
        let Some(w) = self.shell.open.get_mut(wid) else {
            return;
        };
        w.exp = eid.to_string();
        w.sub = Sub::Main;
        w.reload_runs();
        w.selected.clear();
        let Some(d) = &w.dir else {
            let spec = if !w.draft_spec.is_empty() {
                w.draft_spec.clone()
            } else {
                w.spec0.clone()
            };
            if spec.is_empty() {
                return;
            }
            match self
                .engine
                .call("project_load", &serde_json::json!({ "json": spec }))
            {
                Ok(_) => {
                    self.adopt_project();
                    let h = spec_key(&spec);
                    let spec_now = self.spec_json().unwrap_or(spec);
                    let head_key = spec_key(&spec_now);
                    let mut restored_cache = HashMap::new();
                    if let Some(w) = self.shell.open.get_mut(wid) {
                        w.last_hash = h;
                        w.load_error = None;
                        w.undo_head_key = Some(head_key);
                        w.undo_head = Some(spec_now);
                        restored_cache = w.study_params_cache.get(eid).cloned().unwrap_or_default();
                    }
                    self.study_params_cache = restored_cache;
                    self.shell.loaded = Some((wid.to_string(), eid.to_string()));
                    self.status =
                        "Draft workflow (nothing is saved until you change something).".into();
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
        match self.engine.call(
            "project_open",
            &serde_json::json!({ "path": path.to_str().unwrap_or_default() }),
        ) {
            Ok(_) => {
                self.adopt_project();
                let spec_now = self.spec_json().unwrap_or_default();
                let h = spec_key(&spec_now);
                let mut restored_cache = HashMap::new();
                if let Some(w) = self.shell.open.get_mut(wid) {
                    w.last_hash = h.clone();
                    w.load_error = None;
                    w.undo_head_key = (!spec_now.is_empty()).then_some(h);
                    w.undo_head = (!spec_now.is_empty()).then_some(spec_now);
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
            let Some(entry) = self.shell.ws.as_ref().and_then(|w| w.find(id)) else {
                return;
            };
            match WorkflowDir::open_with(&entry.dir, nyx_engine::store_link::card_of) {
                Ok(mut d) => {
                    let mut read_only = false;
                    let mut lock_holder = None;
                    let mut workflow_lock = None;
                    match WorkflowLock::acquire(&d.root) {
                        Ok(Ok(lock)) => workflow_lock = Some(lock),
                        Ok(Err(holder)) => {
                            read_only = true;
                            lock_holder = Some(holder);
                        }
                        Err(e) => self.set_error(format!("Could not acquire workflow lock: {e}")),
                    }
                    if !read_only && d.digest_is_stale() {
                        for eid in
                            d.wf.experiments
                                .iter()
                                .map(|e| e.id.clone())
                                .collect::<Vec<_>>()
                        {
                            let _ = d.rebuild_digest(&eid);
                        }
                    }
                    let mut w = OpenWf::new(id.to_string());
                    w.exp =
                        d.wf.experiments
                            .last()
                            .map(|e| e.id.clone())
                            .unwrap_or_else(|| "e1".into());
                    w.tags = d.wf.tags.clone();
                    w.dir = Some(d);
                    w.read_only = read_only;
                    w.lock_holder = lock_holder;
                    w.workflow_lock = workflow_lock;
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
        if self.shell.page != Page::Workflow(id.to_string()) {
            self.session_signals.record_tab_switch();
        }
        self.shell.page = Page::Workflow(id.to_string());
        if let Some(w) = self.shell.open.get(id) {
            self.last_signal_tab = w.tab;
        }
        self.sync_nys_on_page_change(Some(id));
        let eid = self
            .shell
            .open
            .get(id)
            .map(|w| w.exp.clone())
            .unwrap_or_default();
        if self.shell.loaded.as_ref() != Some(&(id.to_string(), eid.clone())) {
            self.load_experiment(id, &eid);
        }
    }

    /// Takes over an active `workflow.lock` held by another process and reloads the workflow manifest/experiment from disk.
    pub fn take_over_workflow_lock(&mut self, wid: &str) {
        let Some(root) = self
            .shell
            .open
            .get(wid)
            .and_then(|w| w.dir.as_ref())
            .map(|d| d.root.clone())
        else {
            return;
        };
        match WorkflowLock::take_over(&root) {
            Ok(lock) => {
                if let Some(w) = self.shell.open.get_mut(wid) {
                    w.workflow_lock = Some(lock);
                    w.read_only = false;
                    w.lock_holder = None;
                }
                self.reload_workflow_from_disk(wid);
                self.status = "Took over workflow lock and reloaded from disk.".into();
            }
            Err(e) => self.set_error(format!("Could not take over workflow lock: {e}")),
        }
    }

    /// Reloads a workflow's manifest, lock state, runs, and active experiment from disk.
    pub fn reload_workflow_from_disk(&mut self, wid: &str) {
        let Some(root) = self
            .shell
            .open
            .get(wid)
            .and_then(|w| w.dir.as_ref())
            .map(|d| d.root.clone())
        else {
            return;
        };
        match WorkflowDir::open_with(&root, nyx_engine::store_link::card_of) {
            Ok(mut d) => {
                let mut read_only = false;
                let mut lock_holder = None;
                let already_locked = self
                    .shell
                    .open
                    .get(wid)
                    .is_some_and(|w| w.workflow_lock.is_some());
                let mut new_lock = None;
                if !already_locked {
                    match WorkflowLock::acquire(&root) {
                        Ok(Ok(lock)) => new_lock = Some(lock),
                        Ok(Err(holder)) => {
                            read_only = true;
                            lock_holder = Some(holder);
                        }
                        Err(e) => self.set_error(format!("Could not check workflow lock: {e}")),
                    }
                }
                if !read_only && d.digest_is_stale() {
                    for eid in
                        d.wf.experiments
                            .iter()
                            .map(|e| e.id.clone())
                            .collect::<Vec<_>>()
                    {
                        let _ = d.rebuild_digest(&eid);
                    }
                }
                let mut eid = self
                    .shell
                    .open
                    .get(wid)
                    .map(|w| w.exp.clone())
                    .unwrap_or_else(|| "e1".into());
                if d.wf.experiment(&eid).is_none() {
                    eid =
                        d.wf.experiments
                            .last()
                            .map(|e| e.id.clone())
                            .unwrap_or_else(|| "e1".into());
                }
                if let Some(w) = self.shell.open.get_mut(wid) {
                    w.tags = d.wf.tags.clone();
                    w.dir = Some(d);
                    if !already_locked {
                        w.workflow_lock = new_lock;
                        w.read_only = read_only;
                        w.lock_holder = lock_holder;
                    }
                    w.exp = eid.clone();
                    w.reload_runs();
                }
                if self
                    .shell
                    .loaded
                    .as_ref()
                    .is_some_and(|(l_wid, _)| l_wid == wid)
                {
                    self.shell.loaded = None;
                    self.load_experiment(wid, &eid);
                }
                self.refresh_entries();
            }
            Err(e) => self.set_error(format!("Could not reload workflow: {e}")),
        }
    }

    /// Records a spec snapshot for the currently loaded experiment whenever its spec changed, preserving redo until a fresh edit occurs.
    pub fn record_undo_snapshot(&mut self, ctx: &egui::Context) {
        if self.busy.is_some() || ctx.input(|i| i.pointer.any_down()) {
            return;
        }
        let Some((wid, eid)) = self.shell.loaded.clone() else {
            return;
        };
        if self.shell.page != Page::Workflow(wid.clone()) {
            return;
        }
        let Some(has_head) = self
            .shell
            .open
            .get(&wid)
            .filter(|w| w.load_error.is_none() && w.exp == eid)
            .map(|w| w.undo_head.is_some())
        else {
            return;
        };
        if has_head
            && self
                .undo_last_checked
                .as_ref()
                .is_some_and(|(cw, ce, rev, geom, mesh)| {
                    cw == &wid
                        && ce == &eid
                        && *rev == self.edit_revision
                        && geom == &self.geom_edit
                        && mesh == &self.mesh_edit
                })
        {
            return;
        }
        #[cfg(test)]
        self.undo_spec_json_count
            .set(self.undo_spec_json_count.get() + 1);
        let Ok(spec) = self.spec_json() else { return };
        self.undo_last_checked = Some((
            wid.clone(),
            eid.clone(),
            self.edit_revision,
            self.geom_edit.clone(),
            self.mesh_edit.clone(),
        ));
        let Some(w) = self.shell.open.get_mut(&wid) else {
            return;
        };
        let next_key = spec_key(&spec);
        match w.undo_head.take() {
            None => {
                w.undo_head = Some(spec);
                w.undo_head_key = Some(next_key);
            }
            Some(prev) => {
                let prev_key = w.undo_head_key.take().unwrap_or_else(|| spec_key(&prev));
                if next_key != prev_key {
                    let stack = w.undo.entry(eid.clone()).or_default();
                    stack.push(prev);
                    while stack.len() > 50 {
                        stack.remove(0);
                    }
                    w.redo.entry(eid).or_default().clear();
                    w.undo_head = Some(spec);
                    w.undo_head_key = Some(next_key);
                } else {
                    w.undo_head = Some(prev);
                    w.undo_head_key = Some(prev_key);
                }
            }
        }
    }

    /// Restores the previous spec snapshot for the active experiment.
    pub fn undo_edit(&mut self) {
        if self.busy.is_some() {
            self.status = "Cannot undo while a job is running.".into();
            return;
        }
        let Some((wid, eid)) = self.shell.loaded.clone() else {
            self.status = "Nothing to undo.".into();
            return;
        };
        let cur_spec_live = self.spec_json().ok();
        let prev_spec = {
            let Some(w) = self.shell.open.get_mut(&wid) else {
                self.status = "Nothing to undo.".into();
                return;
            };
            if w.load_error.is_some() {
                return;
            }
            let Some(prev) = w.undo.get_mut(&eid).and_then(Vec::pop) else {
                self.status = "Nothing to undo.".into();
                return;
            };
            let cur = cur_spec_live.or_else(|| w.undo_head.clone());
            if let Some(cur_spec) = cur {
                w.redo.entry(eid.clone()).or_default().push(cur_spec);
            }
            w.undo_head_key = Some(spec_key(&prev));
            w.undo_head = Some(prev.clone());
            prev
        };
        match self
            .engine
            .call("project_load", &serde_json::json!({ "json": prev_spec }))
        {
            Ok(_) => {
                let cur_tab = self.tab;
                self.adopt_project();
                self.tab = cur_tab;
                self.last_signal_tab = cur_tab;
                self.rules_dirty = true;
                self.session_signals.record_undo();
                self.shell.undo_toast = Some(("Undid last edit".into(), Instant::now()));
                self.status = "Undid last edit.".into();
            }
            Err(e) => self.set_error(e.to_string()),
        }
    }

    /// Re-applies the most recently undone spec snapshot for the active experiment.
    pub fn redo_edit(&mut self) {
        if self.busy.is_some() {
            self.status = "Cannot redo while a job is running.".into();
            return;
        }
        let Some((wid, eid)) = self.shell.loaded.clone() else {
            self.status = "Nothing to redo.".into();
            return;
        };
        let cur_spec_live = self.spec_json().ok();
        let next_spec = {
            let Some(w) = self.shell.open.get_mut(&wid) else {
                self.status = "Nothing to redo.".into();
                return;
            };
            if w.load_error.is_some() {
                return;
            }
            let Some(next) = w.redo.get_mut(&eid).and_then(Vec::pop) else {
                self.status = "Nothing to redo.".into();
                return;
            };
            let cur = cur_spec_live.or_else(|| w.undo_head.clone());
            if let Some(cur_spec) = cur {
                let u = w.undo.entry(eid.clone()).or_default();
                u.push(cur_spec);
                while u.len() > 50 {
                    u.remove(0);
                }
            }
            w.undo_head_key = Some(spec_key(&next));
            w.undo_head = Some(next.clone());
            next
        };
        match self
            .engine
            .call("project_load", &serde_json::json!({ "json": next_spec }))
        {
            Ok(_) => {
                let cur_tab = self.tab;
                self.adopt_project();
                self.tab = cur_tab;
                self.rules_dirty = true;
                self.shell.undo_toast = Some(("Redid edit".into(), Instant::now()));
                self.status = "Redid edit.".into();
            }
            Err(e) => self.set_error(e.to_string()),
        }
    }

    /// Reverts the active experiment to the version of its last recorded run.
    pub fn revert_to_last_run(&mut self) {
        if self.busy.is_some() {
            self.status = "Cannot revert while a job is running.".into();
            return;
        }
        let Some(wid) = self.ensure_active_workflow() else {
            return;
        };
        if self.shell.open.get(&wid).is_some_and(|w| w.read_only) {
            self.set_error("Workflow is read-only; take over the lock before reverting.");
            return;
        }
        self.flush();
        let (eid, last_run_ver) = {
            let Some(w) = self.shell.open.get(&wid) else {
                return;
            };
            (w.exp.clone(), w.runs.last().map(|r| r.version))
        };
        let Some(v) = last_run_ver else {
            self.status = "No run recorded yet in this experiment.".into();
            return;
        };
        let cur_spec = self.spec_json().ok();
        let res = self
            .shell
            .open
            .get_mut(&wid)
            .and_then(|w| w.dir.as_mut())
            .map(|d| d.restore(v));
        match res {
            Some(Ok((restored_eid, text))) => {
                if let Some(w) = self.shell.open.get_mut(&wid) {
                    if let Some(cur) = cur_spec.or_else(|| w.undo_head.clone()) {
                        let u = w.undo.entry(eid.clone()).or_default();
                        u.push(cur);
                        while u.len() > 50 {
                            u.remove(0);
                        }
                    }
                    w.redo.entry(eid.clone()).or_default().clear();
                }
                if restored_eid == eid {
                    match self
                        .engine
                        .call("project_load", &serde_json::json!({ "json": text }))
                    {
                        Ok(_) => {
                            let cur_tab = self.tab;
                            self.adopt_project();
                            self.tab = cur_tab;
                            self.rules_dirty = true;
                            let h = spec_key(&text);
                            if let Some(w) = self.shell.open.get_mut(&wid) {
                                w.last_hash = h.clone();
                                w.undo_head_key = Some(h);
                                w.undo_head = Some(text);
                            }
                            self.shell.loaded = Some((wid.clone(), eid));
                        }
                        Err(e) => {
                            self.set_error(e.to_string());
                            return;
                        }
                    }
                } else {
                    self.shell.loaded = None;
                    self.load_experiment(&wid, &restored_eid);
                }
                self.shell.undo_toast =
                    Some((format!("Reverted to v{v} (last run)"), Instant::now()));
                self.status = format!("Reverted to v{v} (last run)");
            }
            Some(Err(e)) => self.set_error(e),
            None => {}
        }
    }

    /// Leaves `Page::Settings` back to the last non-Settings page (or Dashboard).
    pub fn leave_settings(&mut self, ctx: &egui::Context) {
        let prev = self.shell.prev_page.take().or_else(|| {
            ctx.data(|d| d.get_temp::<Page>(egui::Id::unique("nyx_last_non_settings_page")))
        });
        match prev {
            Some(Page::Workflow(wid)) if self.shell.open.contains_key(&wid) => {
                self.show_workflow(&wid)
            }
            _ if prev.is_none()
                && self
                    .shell
                    .loaded
                    .as_ref()
                    .is_some_and(|(wid, _)| self.shell.open.contains_key(wid)) =>
            {
                if let Some((wid, _)) = self.shell.loaded.clone() {
                    self.show_workflow(&wid);
                }
            }
            _ => {
                self.shell.page = Page::Dashboard;
                self.sync_nys_on_page_change(None);
                self.refresh_entries();
            }
        }
    }

    /// A new draft workflow from a project (nothing is written until the first change).
    pub fn new_draft(&mut self, title: &str, start: Start) {
        self.flush();
        if let Start::Results(path) = &start {
            // reading the file, meshing its project again and checking the mesh run on a job; the draft workflow is made when it ends (`finish_open`)
            match self
                .engine
                .start_open_results(path.to_str().unwrap_or_default())
            {
                Ok(job) => {
                    self.opening = Some(title.to_string());
                    self.started(
                        job,
                        crate::app::JobKind::Open,
                        format!("Opening {title}"),
                        true,
                    );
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
                if self
                    .cmd(
                        "project_open",
                        serde_json::json!({ "path": path.to_str().unwrap_or_default() }),
                    )
                    .is_none()
                {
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
            let phys = self
                .current
                .and_then(|i| self.results.get(i).and_then(|r| r.physics.clone()))
                .unwrap_or_default();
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
            self.shell.live_run = Some(LiveRun {
                wf_id: wid.clone(),
                exp: eid,
                run: rid.clone(),
                physics: phys,
            });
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
            let h = spec_key(&spec);
            w.spec0 = spec.clone();
            w.draft_spec = spec.clone();
            w.last_hash = h.clone();
            w.undo_head_key = (!spec.is_empty()).then_some(h);
            w.undo_head = (!spec.is_empty()).then_some(spec);
        }
        self.shell.loaded = Some((id.clone(), "e1".into()));
        self.shell.page = Page::Workflow(id.clone());
        self.sync_nys_on_page_change(Some(&id));
        self.shell.sheet = Sheet::None;
        self.status = if shown {
            format!("Opened {title}: its project, mesh and results. Nothing is saved until you change something.")
        } else {
            "New workflow. Nothing is saved until you change something.".into()
        };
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
            if let Some(mut w) = self.shell.open.remove(id) {
                if let Some(lock) = w.workflow_lock.take() {
                    let _ = lock.release();
                }
            }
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
        if !self.shell.active() && self.shell.loaded.is_none() {
            self.compute();
            return;
        }
        let Page::Workflow(wid) = self.shell.page.clone() else {
            self.status = "Open a workflow to compute.".into();
            return;
        };
        if self.shell.loaded.as_ref().map(|l| &l.0) != Some(&wid) {
            self.show_workflow(&wid);
        }
        if self.shell.open.get(&wid).is_some_and(|w| w.read_only) {
            self.set_error("This workflow is read-only (locked by another process). Click Take over before computing.");
            return;
        }
        if let Err(why) = self.can_compute() {
            self.set_error(why);
            return;
        }
        let Some((_, eid)) = self.shell.loaded.clone() else {
            return;
        };
        let Ok(spec) = self.spec_json() else { return };
        // a run needs a folder: a draft gets it now (the run is its first change) when a workspace is attached
        if self.shell.active()
            && self.shell.open.get(&wid).is_some_and(|w| w.dir.is_none())
            && self.persist_draft(&wid, &spec).is_err()
        {
            return;
        }
        // a run is tied to the version that holds exactly this spec, which names the physics on show: the store decides whether that is a new version
        if let Some(w) = self.shell.open.get_mut(&wid) {
            w.last_hash.clear();
        }
        self.flush();
        let params = params_of(&spec);
        self.shell.run = Some(RunCtx {
            wf_id: wid.clone(),
            exp: eid,
            spec_json: spec,
            params,
            started: Instant::now(),
        });
        self.compute();
        if self.busy.is_none() {
            // refused (nothing to solve on, wrong study): there is no job, so no record
            self.shell.run = None;
        }
    }

    fn doc_mesh_hash_and_cells(&self) -> (Option<String>, Option<u64>) {
        self.doc
            .mesh
            .as_deref()
            .map(|m| {
                let hash = self
                    .doc
                    .model
                    .as_deref()
                    .map(|md| md.canonical_blake3().to_string())
                    .unwrap_or_else(|| nyx_engine::vvuq_report::canonical_mixed_mesh_blake3(m));
                (Some(hash), Some(m.n_cells() as u64))
            })
            .unwrap_or((None, None))
    }

    /// A solve finished well: writes its run record (the context `rc` was taken when the solve was taken) and keeps the log with it. Returns the run.
    pub fn record_ok(
        &mut self,
        rc: RunCtx,
        res: &nyx_engine::facade::physics::SolveResult,
        job_log: &[String],
    ) -> Option<LiveRun> {
        let (wf_id, exp) = (rc.wf_id.clone(), rc.exp.clone());
        let (_, study) = Self::physics_and_study_of(&rc.spec_json);
        let (mesh_hash, mesh_cells) = self.doc_mesh_hash_and_cells();
        let rec = RunRecord {
            sec: res.seconds,
            status: RunStatus::Ok,
            params: rc.params.clone(),
            metrics: crate::spans::span("metrics_of", || nyx_engine::store_link::metrics_of(res)),
            physics: Some(res.physics.clone()),
            study,
            mesh_hash,
            mesh_cells,
            exp: exp.clone(),
            scalar_texts: crate::spans::span("scalar_texts_of", || {
                nyx_engine::store_link::scalar_texts_of(res)
            }),
            error_budget_tier: Some(nyx_engine::store_link::infer_error_budget_tier(
                std::slice::from_ref(res),
                None,
            )),
            ..Default::default()
        };
        let mut merged: Vec<String> = Vec::with_capacity(job_log.len() + res.log.len());
        for line in job_log.iter().chain(res.log.iter()) {
            if !line.trim().is_empty() && !merged.iter().any(|existing| existing == line) {
                merged.push(line.clone());
            }
        }
        let log = (!merged.is_empty()).then(|| merged.join("\n"));
        let want_h5 = self.engine.project().output.store_fields
            != Some(nyx_engine::project::StoreFieldsPolicy::None);
        self.write_run(rc, rec, log, want_h5).map(|run| LiveRun {
            wf_id,
            exp,
            run,
            physics: res.physics.clone(),
        })
    }

    /// A convergence check of the result on show has finished: when the engine says the result now rests on a check, the verdict goes into the
    /// run record that solved it (an appended patch line, like a star), so the runs table and a later session know the run was checked.
    pub fn note_check_in_run(&mut self) {
        let Some(live) = self.shell.live_run.clone() else {
            return;
        };
        let Some(check) = self.engine.validated(&live.physics).check else {
            return;
        };
        let patch = RunPatch {
            convergence: Some(check.to_record()),
            ..Default::default()
        };
        let Some(w) = self.shell.open.get_mut(&live.wf_id) else {
            return;
        };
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
        if matches!(d, Deferred::RefreshEntries)
            && self
                .deferred
                .iter()
                .any(|x| matches!(x, Deferred::RefreshEntries))
        {
            return;
        }
        self.deferred.push_back(d);
    }

    /// Does the next piece of work that followed a solve; one piece per call, and `poll` is called once per frame.
    pub fn run_deferred(&mut self) {
        match self.deferred.pop_front() {
            Some(Deferred::Record {
                rc,
                result,
                job_log,
            }) => {
                self.shell.live_run =
                    crate::spans::span("record_ok", || self.record_ok(rc, &result, &job_log));
            }
            Some(Deferred::RefreshEntries) => {
                crate::spans::span("refresh_entries", || self.refresh_entries())
            }
            None => {}
        }
    }

    /// A solve failed or was cancelled.
    pub fn record_end(&mut self, status: RunStatus, error: Option<String>, job_log: &[String]) {
        let Some(rc) = self.shell.run.take() else {
            return;
        };
        let (physics, study) = Self::physics_and_study_of(&rc.spec_json);
        let (mesh_hash, mesh_cells) = self.doc_mesh_hash_and_cells();
        let rec = RunRecord {
            sec: rc.started.elapsed().as_secs_f64(),
            status,
            params: rc.params.clone(),
            error,
            physics,
            study,
            mesh_hash,
            mesh_cells,
            exp: rc.exp.clone(),
            ..Default::default()
        };
        let log = (!job_log.is_empty()).then(|| job_log.join("\n"));
        self.write_run(rc, rec, log, false);
    }

    fn write_run(
        &mut self,
        rc: RunCtx,
        mut rec: RunRecord,
        log: Option<String>,
        export_h5: bool,
    ) -> Option<String> {
        let verbose_log = self.engine.project().output.verbose_log;
        let w = self.shell.open.get_mut(&rc.wf_id)?;
        let rid = {
            let d = w.dir.as_ref()?;
            let (existing, _) = d.runs_all();
            if rec.id.is_empty() {
                nyx_engine::facade::store::runs::next_id(&existing)
            } else {
                rec.id.clone()
            }
        };
        rec.id = rid.clone();
        if rec.exp.is_empty() {
            rec.exp = rc.exp.clone();
        }
        let persist_log = rec.status != RunStatus::Ok || verbose_log;
        let log = log.filter(|text| persist_log && !text.trim().is_empty());
        if let Some(ref text) = log {
            rec.artifacts
                .push(nyx_engine::facade::store::runs::Artifact {
                    kind: "log".into(),
                    path: format!("blobs/{rid}.log"),
                    bytes: text.len() as u64,
                });
        }
        if export_h5 {
            #[cfg(feature = "hdf5")]
            rec.artifacts
                .push(nyx_engine::facade::store::runs::Artifact {
                    kind: "result".into(),
                    path: format!("blobs/{rid}.h5"),
                    bytes: 0,
                });
        }
        let res = crate::spans::span("record_run", || {
            w.dir
                .as_mut()
                .map(|d| d.record_run(&rc.exp, rec, &rc.spec_json))
        })?;
        match res {
            Ok(r) => {
                let d = w.dir.as_mut()?;
                let blobs = d.blobs_dir();
                if let Some(text) = log {
                    let _ = std::fs::create_dir_all(&blobs);
                    let _ = std::fs::write(d.blob_log(&r.id), text);
                }
                if export_h5 {
                    // written on an engine job, from a snapshot of what the engine holds now: the window does not wait for the file
                    #[cfg(feature = "hdf5")]
                    {
                        let _ = std::fs::create_dir_all(&blobs);
                        let target = d.blob_h5(&r.id).to_string_lossy().into_owned();
                        match crate::spans::span("start_export", || {
                            self.engine.start_export_results(&target, false)
                        }) {
                            Ok(job) => {
                                self.exports.insert(job, target.clone());
                                self.export_runs.insert(
                                    job,
                                    (rc.wf_id.clone(), rc.exp.clone(), r.id.clone(), target),
                                );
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
        if self.shell.page != Page::Settings {
            let cur = self.shell.page.clone();
            self.shell.prev_page = Some(cur.clone());
            ctx.data_mut(|d| d.insert_temp(egui::Id::unique("nyx_last_non_settings_page"), cur));
        }
        #[cfg(windows)]
        {
            let clicked = self
                .shell
                .native_menu
                .as_ref()
                .map(|m| m.take())
                .unwrap_or_default();
            for act in clicked {
                self.do_act(&ctx, act);
            }
        }
        if self.shell.page == Page::Settings
            && self.shell.sheet == Sheet::None
            && !self.show_queue
            && !self.shell.confirm_cancel
            && self.nys.confirm_destructive.is_none()
            && ctx.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape))
        {
            self.leave_settings(&ctx);
        }
        self.poll_open_request(&ctx);
        self.refresh_workflow_locks();
        self.record_undo_snapshot(&ctx);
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
        if self.shell.last_refresh.elapsed() > Duration::from_secs(5)
            && self.shell.page == Page::Dashboard
        {
            self.refresh_entries();
        }
        let bar_resp = egui::Panel::top("tabbar")
            .frame(
                egui::Frame::new()
                    .fill(theme::card(&ctx))
                    .inner_margin(egui::Margin::symmetric(14, 8))
                    .stroke(egui::Stroke::new(1.0, theme::line(&ctx))),
            )
            .show(ui, |ui| self.top_bar(ui));
        let tabbar_bottom = bar_resp.response.rect.bottom();
        self.shell.tabbar_bottom_y = tabbar_bottom;
        ctx.data_mut(|d| d.insert_temp(egui::Id::unique("tabbar_bottom_y"), tabbar_bottom));
        if let Some(err) = self.error.clone() {
            egui::Panel::top("shell_error")
                .frame(
                    egui::Frame::new()
                        .fill(theme::card(&ctx))
                        .inner_margin(egui::Margin::symmetric(14, 6))
                        .stroke(egui::Stroke::new(1.0, theme::danger(&ctx))),
                )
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
        if let Page::Workflow(ref wid) = self.shell.page.clone() {
            if let Some(holder) = self
                .shell
                .open
                .get(wid)
                .filter(|w| w.read_only)
                .map(|w| w.lock_holder.clone())
            {
                let mut do_take_over = false;
                let mut do_reload = false;
                egui::Panel::top("wf_readonly_banner")
                    .frame(egui::Frame::new().fill(theme::warm(&ctx)).inner_margin(egui::Margin::symmetric(14, 6)).stroke(egui::Stroke::new(1.0, theme::activity(&ctx))))
                    .show(ui, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            crate::kit::glyph(ui, crate::kit::State::Waiting);
                            let msg = match &holder {
                                Some(h) => format!("Read-only: another nyx process (PID {}) holds the lock on this workflow. Autosave is disabled.", h.pid),
                                None => "Read-only: another process holds the lock on this workflow. Autosave is disabled.".to_string(),
                            };
                            ui.label(RichText::new(msg).color(theme::activity_text(&ctx)).strong());
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("Reload").on_hover_text("Reload workflow from disk and re-check lock").clicked() {
                                    do_reload = true;
                                }
                                if ui.small_button("Take over").on_hover_text("Take ownership of workflow.lock and reload from disk").clicked() {
                                    do_take_over = true;
                                }
                            });
                        });
                    });
                if do_take_over {
                    self.take_over_workflow_lock(wid);
                } else if do_reload {
                    self.reload_workflow_from_disk(wid);
                }
            }
        }
        let full_script =
            self.nys.open && self.nys.expanded && matches!(self.shell.page, Page::Workflow(_));
        if full_script {
            egui::CentralPanel::default()
                .frame(
                    egui::Frame::new()
                        .fill(theme::card(&ctx))
                        .inner_margin(egui::Margin::same(16)),
                )
                .show(ui, |ui| self.sheet_script(ui));
        } else {
            match self.shell.page.clone() {
                Page::Dashboard => self.dashboard_ui(ui),
                Page::Workflow(id) => self.workflow_ui(ui, &id),
                Page::Settings => self.settings_ui(ui),
            }
        }
        self.sheets_ui(&ctx);
        self.nys_confirm_dialog(&ctx);
        self.cancel_dialog(&ctx);
        if let Some(n) = self.shell.notice.clone() {
            egui::Area::new(egui::Id::unique("notice"))
                .order(egui::Order::Tooltip)
                .anchor(egui::Align2::CENTER_BOTTOM, [0.0, -24.0])
                .show(&ctx, |ui| {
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
        self.render_bottom_toasts(&ctx);
        let needs_fast_repaint = self.shell.run.is_some()
            || self.job.is_some()
            || !self.exports.is_empty()
            || (self.shell.loaded.is_some()
                && (self.geometry_dirty
                    || ctx.input(|i| !i.events.is_empty() || i.pointer.any_down())));
        if self.shell.last_tick.elapsed() > Duration::from_millis(1200) {
            self.shell.last_tick = Instant::now();
            if !ctx.input(|i| i.pointer.any_down()) && self.shell.run.is_none() {
                self.flush();
            }
        }
        if needs_fast_repaint {
            ctx.request_repaint_after(Duration::from_millis(1200));
        } else if self.shell.open.values().any(|w| w.workflow_lock.is_some()) {
            ctx.request_repaint_after(Duration::from_secs(5));
        }
    }

    fn refresh_workflow_locks(&mut self) {
        if self.shell.ws.is_none()
            || self.shell.last_lock_heartbeat.elapsed() < Duration::from_secs(5)
        {
            return;
        }
        self.shell.last_lock_heartbeat = Instant::now();
        let mut lost: Vec<(String, PathBuf)> = vec![];
        for (wid, w) in &mut self.shell.open {
            if let Some(lock) = w.workflow_lock.as_mut() {
                if lock.refresh().is_err() {
                    if let Some(d) = &w.dir {
                        lost.push((wid.clone(), d.root.clone()));
                    }
                }
            }
        }
        for (wid, root) in lost {
            if let Some(w) = self.shell.open.get_mut(&wid) {
                if let Some(lock) = w.workflow_lock.take() {
                    std::mem::forget(lock);
                }
                w.read_only = true;
                if let Ok(Err(holder)) = WorkflowLock::acquire(&root) {
                    w.lock_holder = Some(holder);
                }
                self.shell.notice = Some(format!(
                    "Workflow '{}' lock was taken over by another process; switched to read-only.",
                    w.title()
                ));
            }
        }
    }

    fn poll_open_request(&mut self, ctx: &egui::Context) {
        let Some(root) = self.shell.ws.as_ref().map(|w| w.root.clone()) else {
            return;
        };
        let focused = ctx.input(|i| i.focused);
        let interval = if focused {
            Duration::from_secs(1)
        } else {
            Duration::from_secs(5)
        };
        if self.shell.last_open_req_poll.elapsed() < interval {
            return;
        }
        self.shell.last_open_req_poll = Instant::now();
        if let Some(req) = consume_incoming_request(&root) {
            if let Some(p) = req.path {
                self.open_path(p);
            }
            if let Some(other) = req.mismatch_exe {
                let current = std::env::current_exe()
                    .ok()
                    .map(|p| p.display().to_string())
                    .unwrap_or_else(|| "this binary".into());
                self.shell.notice = Some(format!(
                    "Another nyx executable ({other}) tried to open this workspace while this instance ({current}) holds it. Check Settings -> Installation / Binary or `nyx-setup status`."
                ));
            }
            ctx.send_viewport_cmd(egui::ViewportCommand::Focus);
        }
    }

    fn render_bottom_toasts(&mut self, ctx: &egui::Context) {
        let ttl = Duration::from_secs(2);
        if self
            .shell
            .zoom_toast
            .as_ref()
            .is_some_and(|(_, t)| t.elapsed() > ttl)
        {
            self.shell.zoom_toast = None;
        }
        if self
            .shell
            .undo_toast
            .as_ref()
            .is_some_and(|(_, t)| t.elapsed() > ttl)
        {
            self.shell.undo_toast = None;
        }
        let mut pills: Vec<(&'static str, String)> = vec![];
        if let Some((msg, _)) = &self.shell.zoom_toast {
            pills.push(("zoom_toast", msg.clone()));
        }
        if let Some((msg, _)) = &self.shell.undo_toast {
            pills.push(("undo_toast", msg.clone()));
        }
        if pills.is_empty() {
            return;
        }
        let base_y = if self.shell.notice.is_some() {
            -74.0
        } else {
            -24.0
        };
        for (idx, (id_key, msg)) in pills.into_iter().enumerate() {
            let y = base_y - (idx as f32) * 38.0;
            egui::Area::new(egui::Id::unique(id_key))
                .order(egui::Order::Tooltip)
                .interactable(false)
                .anchor(egui::Align2::CENTER_BOTTOM, [0.0, y])
                .show(ctx, |ui| {
                    egui::Frame::new()
                        .fill(theme::card(ctx))
                        .stroke(egui::Stroke::new(1.0, theme::edge(ctx)))
                        .corner_radius(egui::CornerRadius::same(16))
                        .inner_margin(egui::Margin::symmetric(14, 6))
                        .show(ui, |ui| {
                            ui.label(RichText::new(msg).color(theme::text(ctx)));
                        });
                });
        }
        ctx.request_repaint_after(Duration::from_millis(250));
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
        let (k, n, w, o, tab, shift, t, z_undo, z_redo) = ctx.input(|i| (
            key_cmd(i, egui::Key::K, false),
            key_cmd(i, egui::Key::N, false),
            key_cmd(i, egui::Key::W, false),
            key_cmd(i, egui::Key::O, false),
            key_cmd(i, egui::Key::Tab, false) || key_cmd(i, egui::Key::Tab, true),
            i.modifiers.shift
                || i.events.iter().any(|e| matches!(e, egui::Event::Key { pressed: true, modifiers, .. } if modifiers.shift)),
            key_cmd(i, egui::Key::T, true),
            key_cmd(i, egui::Key::Z, false),
            key_cmd(i, egui::Key::Y, false) || key_cmd(i, egui::Key::Z, true),
        ));
        let no_blocking_sheet = self.shell.sheet == Sheet::None
            && !self.show_queue
            && !self.shell.confirm_cancel
            && self.nys.confirm_destructive.is_none();
        if !ctx.egui_wants_keyboard_input() && no_blocking_sheet {
            if z_undo {
                self.undo_edit();
            } else if z_redo {
                self.redo_edit();
            }
        }
        if k {
            self.shell.sheet = if self.shell.sheet == Sheet::Palette {
                Sheet::None
            } else {
                Sheet::Palette
            };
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
            let pages: Vec<Page> = std::iter::once(Page::Dashboard)
                .chain(self.shell.tabs.iter().map(|t| Page::Workflow(t.clone())))
                .collect();
            let i = pages
                .iter()
                .position(|p| *p == self.shell.page)
                .unwrap_or(0);
            let next = if shift {
                (i + pages.len() - 1) % pages.len()
            } else {
                (i + 1) % pages.len()
            };
            match pages[next].clone() {
                Page::Workflow(id) => self.show_workflow(&id),
                p => {
                    self.flush();
                    if self.shell.page != p {
                        self.session_signals.record_tab_switch();
                    }
                    self.shell.page = p;
                    self.sync_nys_on_page_change(None);
                }
            }
        }
    }

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let running_wf = self.shell.run.as_ref().map(|r| r.wf_id.clone());
        let sweep_running_wf = self
            .sweep
            .as_ref()
            .filter(|sw| !sw.complete())
            .map(|sw| sw.wf_id.clone());
        let activity = self.activity();
        let busy_visible = !activity.is_idle() || activity.paused || self.show_queue;
        let busy_w = if busy_visible {
            let font = egui::TextStyle::Body.resolve(ui.style());
            let g = ui
                .painter()
                .layout_no_wrap(activity.chip_text(), font, theme::text(&ctx));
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
                ui.label(
                    RichText::new("Nyx")
                        .font(theme::title(24.0))
                        .color(theme::accent(&ctx)),
                );
            }
            let on_dash = self.shell.page == Page::Dashboard;
            let mut go_dash = crate::kit::tab(ui, "dashboard", "Dashboard", on_dash, None, false)
                .select
                .clicked();
            let mut close = None;
            let mut close_others: Option<String> = None;
            let mut pin_tab: Option<String> = None;
            let mut notes_tab: Option<String> = None;
            let mut versions_tab: Option<String> = None;
            let mut folder_tab: Option<String> = None;
            let mut show = None;
            let mut open_recent = None;
            let gap = ui.spacing().item_spacing.x;
            let font_btn = egui::TextStyle::Button.resolve(ui.style());
            let compact_lbl = self.shell.settings().compact_labels;
            let settings_w = if compact_lbl {
                32.0
            } else {
                ui.painter()
                    .layout_no_wrap("Settings".into(), font_btn.clone(), theme::text(&ctx))
                    .size()
                    .x
                    + 46.0
            };
            let feedback_w = ui
                .painter()
                .layout_no_wrap("Feedback".into(), font_btn.clone(), theme::text(&ctx))
                .size()
                .x
                + 24.0;
            let update_pill = self.updater.visible_pill().cloned();
            let update_reserve = if let Some(rel) = &update_pill {
                let lbl = format!("v{} available", rel.version);
                let pw = ui
                    .painter()
                    .layout_no_wrap(lbl, font_btn.clone(), theme::accent(&ctx))
                    .size()
                    .x
                    + 24.0;
                pw + 26.0 + gap
            } else {
                0.0
            };
            let avail_after_dash = ui.available_width();
            let search_full = avail_after_dash >= 720.0;
            let search_w = if search_full { 250.0 } else { 150.0 };
            let search_label = if search_full {
                "Search or run anything        Ctrl K"
            } else {
                "Search  Ctrl K"
            };
            let busy_reserve = if busy_w > 0.0 { busy_w + gap } else { 0.0 };
            let ids: Vec<String> = self
                .shell
                .tabs
                .iter()
                .filter(|i| self.shell.open.contains_key(*i))
                .cloned()
                .collect();
            let active = ids
                .iter()
                .position(|i| self.shell.page == Page::Workflow(i.clone()));
            let max_menu_label = if ids.is_empty() {
                "▾".to_string()
            } else {
                format!("+{} ▾", ids.len())
            };
            let menu_reserve = ui
                .painter()
                .layout_no_wrap(max_menu_label, font_btn, theme::text(&ctx))
                .size()
                .x
                + 24.0;
            let controls_reserve = 34.0
                + gap
                + menu_reserve
                + gap
                + busy_reserve
                + update_reserve
                + search_w
                + gap
                + feedback_w
                + gap
                + settings_w
                + 16.0;
            let max_tabs_w = (avail_after_dash - controls_reserve).max(0.0);
            // the workflow tabs that fit (ADR 124): the titles shorten before a tab is dropped, and a tab that does not fit whole is not drawn (the ▾ menu lists them all);
            // nothing scrolls, so no tab is ever half out of view
            let mut chars = 22;
            let (mut titles, from, to) = loop {
                let titles: Vec<String> = ids
                    .iter()
                    .map(|i| crate::fmt::ellipsize(&self.shell.open[i].title(), chars))
                    .collect();
                let widths: Vec<f32> = titles
                    .iter()
                    .map(|t| crate::kit::tab_width(ui, t, true, true))
                    .collect();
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
            if to > from && to - from == 1 {
                let idx = from;
                if crate::kit::tab_width(ui, &titles[idx], true, true) > max_tabs_w {
                    let full_title = self.shell.open[&ids[idx]].title();
                    let clamped = crate::fmt::ellipsize_to_width(&full_title, max_tabs_w, |t| {
                        crate::kit::tab_width(ui, t, true, true)
                    });
                    if crate::kit::tab_width(ui, &clamped, true, true) <= max_tabs_w {
                        titles[idx] = clamped;
                    }
                }
            }
            for (pos_in_slice, id) in ids[from..to].iter().enumerate() {
                let w = &self.shell.open[id];
                let on = self.shell.page == Page::Workflow(id.clone());
                let title = &titles[from + pos_in_slice];
                let running = running_wf.as_deref() == Some(id.as_str())
                    || sweep_running_wf.as_deref() == Some(id.as_str());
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
                let has_dir = w.dir.is_some();
                let pinned = w.dir.as_ref().is_some_and(|d| d.wf.pinned);
                hit.select.clone().on_hover_text(format!(
                    "{} · {} (right-click for menu)",
                    w.title(),
                    state.word()
                ));
                if hit.select.clicked() {
                    show = Some(id.clone());
                }
                if hit.select.middle_clicked() {
                    close = Some(id.clone());
                }
                hit.select.context_menu(|ui| {
                    if !on && ui.button("Switch to tab").clicked() {
                        show = Some(id.clone());
                        ui.close();
                    }
                    if ui
                        .button(if pinned {
                            "Unpin from dashboard"
                        } else {
                            "Pin to dashboard"
                        })
                        .clicked()
                    {
                        pin_tab = Some(id.clone());
                        ui.close();
                    }
                    if ui.button("Notes").clicked() {
                        notes_tab = Some(id.clone());
                        ui.close();
                    }
                    if ui
                        .add_enabled(has_dir, egui::Button::new("Versions…"))
                        .clicked()
                    {
                        versions_tab = Some(id.clone());
                        ui.close();
                    }
                    if ui
                        .add_enabled(has_dir, egui::Button::new("Open workflow folder"))
                        .clicked()
                    {
                        folder_tab = Some(id.clone());
                        ui.close();
                    }
                    ui.separator();
                    if ui.button("Close tab (Ctrl+W)").clicked() {
                        close = Some(id.clone());
                        ui.close();
                    }
                    if ui
                        .add_enabled(ids.len() > 1, egui::Button::new("Close other tabs"))
                        .clicked()
                    {
                        close_others = Some(id.clone());
                        ui.close();
                    }
                });
                if let Some(c) = hit.close {
                    if c.on_hover_text("Close the tab (Ctrl+W). The workflow is already saved.")
                        .clicked()
                    {
                        close = Some(id.clone());
                    }
                }
            }
            if ui
                .add(
                    egui::Button::new(RichText::new("+").size(18.0))
                        .min_size(Vec2::new(34.0, 34.0)),
                )
                .on_hover_text("New workflow (Ctrl+N)")
                .clicked()
            {
                self.shell.sheet = Sheet::New;
            }
            let hidden = ids.len().saturating_sub(to - from);
            let menu_label = if hidden > 0 {
                format!("+{hidden} ▾")
            } else {
                "▾".to_string()
            };
            ui.menu_button(menu_label, |ui| {
                ui.set_min_width(250.0);
                ui.add(
                    egui::TextEdit::singleline(&mut self.shell.tab_menu_q)
                        .hint_text("Filter open or recent…")
                        .desired_width(236.0),
                );
                let q = self.shell.tab_menu_q.trim().to_ascii_lowercase();
                ui.add_space(4.0);
                crate::kit::label_caps(ui, "Open tabs", "");
                let mut any_open = false;
                for id in self.shell.tabs.clone() {
                    let Some(w) = self.shell.open.get(&id) else {
                        continue;
                    };
                    let title = w.title();
                    if !q.is_empty() && !title.to_ascii_lowercase().contains(&q) {
                        continue;
                    }
                    any_open = true;
                    let on = self.shell.page == Page::Workflow(id.clone());
                    ui.horizontal(|ui| {
                        if ui.selectable_label(on, &title).clicked() {
                            show = Some(id.clone());
                            ui.close();
                        }
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if ui.small_button("×").on_hover_text("Close tab").clicked() {
                                close = Some(id.clone());
                            }
                        });
                    });
                }
                if !any_open {
                    ui.label(crate::kit::muted(ui, "No matching open tabs"));
                }
                let recent: Vec<(String, String)> = self
                    .shell
                    .entries
                    .iter()
                    .filter(|e| !self.shell.tabs.contains(&e.wf.id))
                    .filter(|e| q.is_empty() || e.wf.title.to_ascii_lowercase().contains(&q))
                    .take(8)
                    .map(|e| (e.wf.id.clone(), e.wf.title.clone()))
                    .collect();
                if !recent.is_empty() {
                    ui.separator();
                    crate::kit::label_caps(ui, "Recent", "");
                    for (rid, rtitle) in recent {
                        if ui.button(rtitle).clicked() {
                            open_recent = Some(rid);
                            ui.close();
                        }
                    }
                }
                ui.separator();
                if ui.selectable_label(on_dash, "Dashboard").clicked() {
                    go_dash = true;
                    ui.close();
                }
                if ui.button("New workflow (Ctrl+N)").clicked() {
                    self.shell.sheet = Sheet::New;
                    ui.close();
                }
            })
            .response
            .on_hover_text(if from > 0 || to < ids.len() {
                format!("All open tabs ({} of {} are shown)", to - from, ids.len())
            } else {
                "All open tabs".to_string()
            });
            if go_dash {
                self.flush();
                if self.shell.page != Page::Dashboard {
                    self.session_signals.record_tab_switch();
                }
                self.shell.page = Page::Dashboard;
                self.sync_nys_on_page_change(None);
                self.refresh_entries();
            }
            if let Some(id) = open_recent {
                self.open_tab(&id, true);
            }
            if let Some(id) = show {
                self.show_workflow(&id);
            }
            if let Some(id) = pin_tab {
                if self.ensure_dir(&id) {
                    if let Some(Err(e)) = self
                        .shell
                        .open
                        .get_mut(&id)
                        .and_then(|w| w.dir.as_mut())
                        .map(|d| d.set_pinned(!d.wf.pinned))
                    {
                        self.set_error(e);
                    }
                    self.refresh_entries();
                }
            }
            if let Some(id) = notes_tab {
                self.show_workflow(&id);
                if let Some(w) = self.shell.open.get_mut(&id) {
                    w.notes_open = true;
                }
            }
            if let Some(id) = versions_tab {
                self.show_workflow(&id);
                if self.shell.open.get(&id).is_some_and(|w| w.dir.is_some()) {
                    self.shell.sheet = Sheet::Versions;
                    self.shell.version_sel = None;
                }
            }
            if let Some(id) = folder_tab {
                if let Some(d) = self
                    .shell
                    .open
                    .get(&id)
                    .and_then(|w| w.dir.as_ref())
                    .map(|d| d.root.clone())
                {
                    self.reveal(&d);
                }
            }
            if let Some(id) = close {
                self.close_tab(&id);
            }
            if let Some(keep_id) = close_others {
                let others: Vec<String> = self
                    .shell
                    .tabs
                    .iter()
                    .filter(|t| *t != &keep_id)
                    .cloned()
                    .collect();
                for oid in others {
                    self.close_tab(&oid);
                }
                if self.shell.open.contains_key(&keep_id) {
                    self.show_workflow(&keep_id);
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.spacing_mut().item_spacing.x = 10.0;
                if crate::kit::action_button(
                    ui,
                    &crate::commands::CMD_SETTINGS,
                    crate::kit::ActionOpts {
                        show_label: !compact_lbl,
                        selected: self.shell.page == Page::Settings,
                        group: "topbar",
                        min_height: Some(32.0),
                        ..Default::default()
                    },
                )
                .activated
                {
                    self.flush();
                    if self.shell.page != Page::Settings {
                        let prev = self.shell.page.clone();
                        self.shell.prev_page = Some(prev.clone());
                        ctx.data_mut(|d| {
                            d.insert_temp(egui::Id::unique("nyx_last_non_settings_page"), prev)
                        });
                        self.session_signals.record_tab_switch();
                    }
                    self.shell.page = Page::Settings;
                    self.sync_nys_on_page_change(None);
                }
                if ui
                    .add(
                        egui::Button::new(RichText::new("Feedback").color(theme::muted(&ctx)))
                            .min_size(Vec2::new(0.0, 32.0)),
                    )
                    .on_hover_text(
                        "Send quick pulse or detailed feedback (nothing is sent automatically)",
                    )
                    .clicked()
                {
                    self.user_feedback.status_msg = None;
                    self.shell.sheet = Sheet::Feedback;
                }
                if let Some(rel) = update_pill {
                    let dismiss = ui
                        .add(
                            egui::Button::new(RichText::new("×").color(theme::muted(&ctx)))
                                .frame(false)
                                .min_size(Vec2::new(20.0, 28.0)),
                        )
                        .on_hover_text("Dismiss update notice for this session");
                    if dismiss.clicked() {
                        self.updater.dismissed = true;
                    }
                    let pill = ui
                        .add(
                            egui::Button::new(
                                RichText::new(format!("v{} available", rel.version))
                                    .color(theme::accent(&ctx))
                                    .size(12.5),
                            )
                            .fill(theme::tint(&ctx))
                            .stroke(egui::Stroke::new(1.0, theme::accent(&ctx)))
                            .corner_radius(egui::CornerRadius::same(12))
                            .min_size(Vec2::new(0.0, 28.0)),
                        )
                        .on_hover_text("Open Settings to install update or view release notes");
                    if pill.clicked() {
                        self.flush();
                        if self.shell.page != Page::Settings {
                            let prev = self.shell.page.clone();
                            self.shell.prev_page = Some(prev.clone());
                            ctx.data_mut(|d| {
                                d.insert_temp(egui::Id::unique("nyx_last_non_settings_page"), prev)
                            });
                            self.session_signals.record_tab_switch();
                        }
                        self.shell.page = Page::Settings;
                        self.sync_nys_on_page_change(None);
                    }
                }
                let search = ui.add(
                    egui::Button::new(RichText::new(search_label).color(theme::muted(&ctx)))
                        .min_size(Vec2::new(search_w, 32.0)),
                );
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
        let ext = p
            .extension()
            .and_then(|e| e.to_str())
            .unwrap_or("")
            .to_lowercase();
        if ext != "nys" {
            self.nys.open = false;
        }
        if ext == "h5" {
            let title = p
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("Results")
                .to_string();
            self.new_draft(&title, Start::Results(p));
        } else if ext == "nyx" {
            let ins = nyx_engine::facade::store::archive::inspect(
                &p,
                &nyx_engine::facade::store::archive::Limits::default(),
            );
            self.shell.open_file = Some((p, ins));
            self.shell.sheet = Sheet::Open;
        } else if ext == "nys" {
            self.open_nys_file(p);
        } else {
            let title = p
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("Imported project")
                .trim_end_matches(".nyx")
                .to_string();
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
            let key: String = d
                .name
                .chars()
                .map(|c| {
                    if c.is_ascii_alphanumeric() {
                        c.to_ascii_lowercase()
                    } else {
                        '_'
                    }
                })
                .collect();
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
    Some(ctx.load_texture(
        "nyx-mark",
        egui::ColorImage::from_rgba_unmultiplied(size, img.as_raw()),
        egui::TextureOptions::LINEAR,
    ))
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
        let want = theme::Look {
            dark,
            high_contrast: theme::resolve_contrast(&s.contrast),
            reduce_motion: s.reduce_motion,
        };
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
        eng.call(
            "set_param",
            &serde_json::json!({ "name": "w", "value": 5e-7 }),
        )
        .unwrap();
        eng.call(
            "set_param",
            &serde_json::json!({ "name": "h_si", "value": 2.2e-7 }),
        )
        .unwrap();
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
        app.new_draft(
            "Draft Electrostatic",
            Start::Blank {
                physics: "dfs".into(),
                three_d: false,
            },
        );
        let id_a = app.shell.tabs[0].clone();
        assert_eq!(app.active().as_deref(), Some("dfs"));
        assert_eq!(app.shell.loaded, Some((id_a.clone(), "e1".into())));

        app.new_draft(
            "Draft Solid",
            Start::Blank {
                physics: "sms".into(),
                three_d: false,
            },
        );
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
        eng.call("add_physics", &serde_json::json!({ "physics": "sms" }))
            .unwrap();
        let a = eng.project().to_json();
        eng.call("set_active", &serde_json::json!({ "physics": "sms" }))
            .unwrap();
        let b = eng.project().to_json();
        eng.call("set_active", &serde_json::json!({ "physics": "ems" }))
            .unwrap();
        assert_ne!(a, b, "the saved text does name the physics on show");
        assert_eq!(
            spec_key(&a),
            spec_key(&b),
            "a switch of the physics on show is not a change of the workflow"
        );
        eng.call(
            "set_param",
            &serde_json::json!({ "name": "w", "value": 5e-7 }),
        )
        .unwrap();
        assert_ne!(
            spec_key(&a),
            spec_key(&eng.project().to_json()),
            "a parameter is a change"
        );
    }

    #[test]
    fn choosing_the_physics_on_show_writes_no_version() {
        let mut app = App::with_context(egui::Context::default());
        let root = std::env::temp_dir().join(format!("nyx-active-switch-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        app.attach_workspace(root.clone());
        app.new_draft(
            "Two physics",
            Start::Blank {
                physics: "ems".into(),
                three_d: false,
            },
        );
        let id = app.shell.tabs[0].clone();
        app.cmd("add_physics", serde_json::json!({ "physics": "sms" }));
        app.flush();
        let version = |a: &App| a.shell.open[&id].dir.as_ref().map(|d| d.wf.version);
        let before = version(&app);
        assert!(before.is_some(), "the first change made the folder");
        let other = if app.active().as_deref() == Some("ems") {
            "sms"
        } else {
            "ems"
        };
        app.cmd("set_active", serde_json::json!({ "physics": other }));
        app.flush();
        assert_eq!(
            version(&app),
            before,
            "a switch of the physics on show wrote a version"
        );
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

        let (inner_4k, _, exceeds_4k) = compute_startup_window_size(
            [1400.0, 860.0],
            [900.0, 600.0],
            2.0,
            Some([3840.0, 2160.0]),
        );
        assert_eq!(inner_4k, [2800.0, 1720.0]);
        assert!(!exceeds_4k);
        let (inner_small, min_small, exceeds_small) = compute_startup_window_size(
            [1400.0, 860.0],
            [900.0, 600.0],
            1.0,
            Some([1366.0, 768.0]),
        );
        assert_eq!(inner_small, [1350.0, 720.0]);
        assert_eq!(min_small, [900.0, 600.0]);
        assert!(exceeds_small);

        assert_eq!(
            default_restored_window_size([1400.0, 860.0], Some([2560.0, 1440.0])),
            [2176.0, 1224.0]
        );
        assert_eq!(
            default_restored_window_size([1400.0, 860.0], None),
            [1400.0, 860.0]
        );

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

    #[test]
    fn consume_open_request_rejects_symlinks_and_reads_regular_request() {
        let dir = nyx_engine::path_guard::create_private_temp_dir("nyx-shell-openreq").unwrap();
        let req = dir.join("open-request.json");
        let outside = dir.join("outside.json");
        std::fs::write(&outside, br#"{"path":"/tmp/evil.nyx"}"#).unwrap();
        #[cfg(unix)]
        std::os::unix::fs::symlink(&outside, &req).unwrap();
        #[cfg(windows)]
        {
            let target_dir = dir.join("outside_dir");
            std::fs::create_dir_all(&target_dir).unwrap();
            let st = std::process::Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(&req)
                .arg(&target_dir)
                .output()
                .unwrap();
            assert!(
                st.status.success(),
                "mklink failed: {}",
                String::from_utf8_lossy(&st.stdout)
            );
        }
        assert!(
            consume_open_request(&dir).is_none(),
            "must refuse symlink/junction open-request.json"
        );
        let _ = std::fs::remove_dir(&req);
        let _ = std::fs::remove_file(&req);

        nyx_engine::path_guard::write_private_atomic(&req, br#"{"path":"C:/work/demo.nyx"}"#)
            .unwrap();
        assert_eq!(
            consume_open_request(&dir),
            Some(PathBuf::from("C:/work/demo.nyx"))
        );
        assert!(!req.exists());

        nyx_engine::path_guard::write_private_atomic(
            &req,
            br#"{"mismatch_exe":"D:/cargo/bin/nyx.exe"}"#,
        )
        .unwrap();
        assert_eq!(
            consume_incoming_request(&dir),
            Some(IncomingOpenRequest {
                path: None,
                mismatch_exe: Some("D:/cargo/bin/nyx.exe".into()),
            })
        );
        assert!(!req.exists());

        let _ = std::fs::remove_dir_all(&dir);
    }
}
