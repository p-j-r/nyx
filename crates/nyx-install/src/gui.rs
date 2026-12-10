// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Minimalist 680x560 ADR 88 GUI wizard over `eframe 0.37` (`glow` renderer, ~5-6 MB standalone binary).

use crate::bundle::{exe_filename, IntegrityVerifier, PayloadSource};
use crate::cli::{Action, ParsedArgs};
use crate::connect_hook::{self, ConnectPolicy};
use crate::discovery::{discover_all_installations, DiscoveredInstall};
use crate::manifest::{InstallScope, TargetOs};
use crate::notices::CORRESPONDING_SOURCE_URL;
use crate::platform::{native_backend, HostPaths};
use crate::process::OsProcessInspector;
use crate::report::InstallReport;
use crate::safety::paths_overlap;
use crate::tokens;
use crate::tx::{
    collect_shadow_warnings, failure_kind_of, run_install_or_upgrade, run_repair, run_uninstall,
    TxFailureKind, TxOptions, TxProgress,
};
use crate::update::SemVer;
use eframe::egui::{self, CornerRadius, Margin, RichText, Stroke, Vec2, Visuals};
use nyx_connect::{plain_path, Status};
use nyx_store::workspace::{
    resolve_workspace_root_with, validate_workspace_dir_with, WorkspaceConfigEnv, WorkspaceSource,
};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::mpsc::{self, Receiver};
use std::sync::Arc;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Step {
    Welcome,
    Options,
    Progress,
    Done,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum WizardMode {
    InstallOrUpgrade,
    UninstallOrRepair,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ExistingInstallChoice {
    UpgradeOrReplace,
    UninstallFirst,
}

enum WorkerMsg {
    Progress(TxProgress),
    Log(String),
    Finished(Box<Result<InstallReport, (TxFailureKind, String)>>),
}

struct WizardApp {
    mode: WizardMode,
    step: Step,
    is_upgrade: bool,
    existing_version: Option<String>,
    discovered: Vec<DiscoveredInstall>,
    selected_install_idx: usize,
    existing_choice: ExistingInstallChoice,
    shadow_warnings: Vec<String>,
    source_version: String,
    scope: InstallScope,
    custom_prefix: String,
    workspace_dir: String,
    default_workspace_dir: String,
    workspace_explicit: bool,
    initial_ws_configured: bool,
    cfg_env: WorkspaceConfigEnv,
    add_path: bool,
    desktop: bool,
    desktop_shortcut: bool,
    file_assoc: bool,
    uninstall_repair: bool,
    purge_cache: bool,
    force_terminate_procs: bool,
    force_pause_queue: bool,
    force_foreign_symlinks: bool,
    host_selected: BTreeMap<String, bool>,
    host_rows: Vec<(String, String, Status, PathBuf)>,
    mcp_preview_exe: PathBuf,
    source: Option<Arc<PayloadSource>>,
    progress: f32,
    progress_label: String,
    logs: Vec<String>,
    show_logs: bool,
    rx: Option<Receiver<WorkerMsg>>,
    report: Option<InstallReport>,
    error: Option<(TxFailureKind, String)>,
    copied_snippet: Option<String>,
    allow_root_user: bool,
    hw: nyx_store::hardware::HardwareSnapshot,
    compute_mode: nyx_store::compute::ComputeMode,
    run_speed_check: bool,
    cancel_calibration: Arc<std::sync::atomic::AtomicBool>,
}

fn load_icon() -> Option<egui::IconData> {
    let img = image::load_from_memory(include_bytes!("../../../docs/brand/nyx-mark.png"))
        .ok()?
        .to_rgba8();
    let img = image::imageops::resize(&img, 128, 128, image::imageops::FilterType::Lanczos3);
    Some(egui::IconData {
        rgba: img.into_raw(),
        width: 128,
        height: 128,
    })
}

pub fn run_wizard(
    action: Action,
    parsed: ParsedArgs,
    source: Option<PayloadSource>,
) -> anyhow::Result<()> {
    let backend = native_backend();
    let paths = HostPaths::detect();
    let current_exe = std::env::current_exe().ok();
    let cfg_env = paths.workspace_config_env(backend.os());
    let (resolved_ws, ws_source) = resolve_workspace_root_with(&cfg_env);
    let default_ws_env = WorkspaceConfigEnv {
        nyx_workspace_env: None,
        no_user_config: true,
        ..cfg_env.clone()
    };
    let (default_ws, _) = resolve_workspace_root_with(&default_ws_env);
    let initial_ws_configured = ws_source == WorkspaceSource::Config;
    let (workspace_dir, workspace_explicit) = match parsed.tx.workspace_dir {
        Some(ref ws) => (ws.display().to_string(), true),
        None => (resolved_ws.display().to_string(), initial_ws_configured),
    };

    let discovered = discover_all_installations(
        parsed.tx.prefix.as_deref(),
        current_exe.as_deref(),
        backend.as_ref(),
        &paths,
    );
    let existing_ver = discovered.first().and_then(|d| d.version.clone());

    let mode = match action {
        Action::Uninstall | Action::Repair => WizardMode::UninstallOrRepair,
        _ => WizardMode::InstallOrUpgrade,
    };

    let source_version = source
        .as_ref()
        .and_then(|s| s.metadata_summary(&IntegrityVerifier).ok())
        .map(|o| o.toc.nyx_version)
        .unwrap_or_else(|| env!("CARGO_PKG_VERSION").to_string());

    let scope = parsed.tx.scope;
    let default_root = match parsed.tx.prefix.clone() {
        Some(p) => p,
        None => backend.default_install_root(scope, &paths)?,
    };
    let layout = backend.resolve_layout(&default_root, scope, &paths);
    let mcp_preview_exe = layout.bin_dir.join(exe_filename("nyx-mcp", backend.os()));
    let (_shadow_report, shadow_warnings) =
        collect_shadow_warnings(&layout.bin_dir, scope, backend.as_ref(), &paths);

    let mut host_selected = BTreeMap::new();
    let mut host_rows = Vec::new();
    if let Some(env) = paths.connect_env(backend.os()) {
        for h in nyx_connect::list(&env, &mcp_preview_exe) {
            let default_on = matches!(h.status, Status::NotConnected | Status::Connected)
                || matches!(&h.status, Status::Stale { found } if !nyx_connect::is_cargo_build_tree(Path::new(found)));
            host_selected.insert(h.id.to_string(), default_on);
            host_rows.push((h.id.to_string(), h.name.to_string(), h.status, h.config));
        }
    }

    let hw = nyx_store::hardware::probe_hardware();
    let compute_mode = parsed
        .tx
        .compute_profile
        .or_else(|| nyx_store::compute::read_compute_preferences_with(&cfg_env).map(|p| p.mode))
        .unwrap_or(nyx_store::compute::ComputeMode::Balanced);
    let run_speed_check = parsed.tx.calibrate;
    let cancel_calibration = Arc::new(std::sync::atomic::AtomicBool::new(false));

    let app = WizardApp {
        mode,
        step: Step::Welcome,
        is_upgrade: !discovered.is_empty(),
        existing_version: existing_ver,
        discovered,
        selected_install_idx: 0,
        existing_choice: ExistingInstallChoice::UpgradeOrReplace,
        shadow_warnings,
        source_version,
        scope,
        custom_prefix: default_root.display().to_string(),
        workspace_dir,
        default_workspace_dir: default_ws.display().to_string(),
        workspace_explicit,
        initial_ws_configured,
        cfg_env,
        add_path: parsed.tx.add_path,
        desktop: parsed.tx.desktop,
        desktop_shortcut: parsed.tx.desktop_shortcut,
        file_assoc: parsed.tx.file_assoc,
        uninstall_repair: action == Action::Repair,
        purge_cache: parsed.tx.purge_cache,
        force_terminate_procs: parsed.tx.force_terminate_procs,
        force_pause_queue: parsed.tx.force_pause_queue,
        force_foreign_symlinks: parsed.tx.force_foreign_symlinks,
        host_selected,
        host_rows,
        mcp_preview_exe,
        source: source.map(Arc::new),
        progress: 0.0,
        progress_label: String::new(),
        logs: Vec::new(),
        show_logs: false,
        rx: None,
        report: None,
        error: None,
        copied_snippet: None,
        allow_root_user: parsed.tx.allow_root_user,
        hw,
        compute_mode,
        run_speed_check,
        cancel_calibration,
    };

    let mut viewport = egui::ViewportBuilder::default()
        .with_inner_size([680.0, 560.0])
        .with_min_inner_size([600.0, 480.0])
        .with_title("nyx Setup");
    if let Some(icon) = load_icon() {
        viewport = viewport.with_icon(icon);
    }

    let native_opts = eframe::NativeOptions {
        viewport,
        ..Default::default()
    };
    eframe::run_native("nyx Setup", native_opts, Box::new(|_cc| Ok(Box::new(app))))
        .map_err(|e| anyhow::anyhow!("GUI startup failed: {e}"))
}

fn preview_plan_sentence(
    hw: &nyx_store::hardware::HardwareSnapshot,
    mode: nyx_store::compute::ComputeMode,
) -> String {
    let prefs = nyx_store::compute::ComputePreferences {
        mode,
        ..Default::default()
    };
    let env = nyx_store::compute::ComputeEnvOverrides::detect();
    let plan = nyx_store::compute::derive_compute_plan(hw, Some(&prefs), &env);
    if plan.max_concurrent_solves > 1 {
        format!(
            "Runs up to {} experiments at once ({} CPU threads each when sharing, {} when solo).",
            plan.max_concurrent_solves, plan.slot_threads, plan.single_job_threads
        )
    } else {
        format!(
            "Runs 1 experiment at a time using up to {} CPU threads.",
            plan.single_job_threads
        )
    }
}

fn choose_install_prefix_for(picked: &Path, nyx_exe_name: &str) -> PathBuf {
    let ends_with_nyx = picked
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.eq_ignore_ascii_case("nyx") || n.eq_ignore_ascii_case("nyx.app"));
    let has_install = picked.join("install-manifest.json").is_file()
        || picked.join("bin").join(nyx_exe_name).is_file()
        || picked.join(nyx_exe_name).is_file();
    if ends_with_nyx || has_install {
        picked.to_path_buf()
    } else {
        picked.join("nyx")
    }
}

fn choose_install_prefix(picked: &Path, os: TargetOs) -> PathBuf {
    choose_install_prefix_for(picked, &exe_filename("nyx", os))
}

fn format_elevation_command_for(
    setup_exe: &Path,
    mode: WizardMode,
    uninstall_repair: bool,
    scope: InstallScope,
    prefix: Option<&Path>,
    os: TargetOs,
) -> String {
    let sub = match mode {
        WizardMode::UninstallOrRepair if uninstall_repair => "repair",
        WizardMode::UninstallOrRepair => "uninstall",
        WizardMode::InstallOrUpgrade => "install",
    };
    let exe_str = setup_exe.display().to_string();
    let quote = |s: &str| {
        if s.contains(' ') {
            format!("\"{s}\"")
        } else {
            s.to_string()
        }
    };
    let mut parts = Vec::new();
    if os == TargetOs::Windows {
        parts.push(if exe_str.contains(' ') {
            format!("& \"{}\"", exe_str)
        } else {
            exe_str
        });
    } else {
        parts.push("sudo".to_string());
        parts.push(quote(&exe_str));
    }
    parts.push(sub.to_string());
    if scope == InstallScope::System {
        parts.push("--system".to_string());
    }
    if let Some(p) = prefix {
        parts.push("--prefix".to_string());
        parts.push(quote(&p.display().to_string()));
    }
    parts.push("--cli".to_string());
    parts.join(" ")
}

fn compare_versions_label(existing: Option<&str>, payload: &str) -> String {
    match existing {
        None => "Unmanifested installation found".to_string(),
        Some(old) => match (SemVer::parse(old), SemVer::parse(payload)) {
            (Ok(o), Ok(n)) if n > o => format!("Upgrade {old} → {payload}"),
            (Ok(o), Ok(n)) if n == o => format!("Same version already installed ({old})"),
            (Ok(o), Ok(n)) if n < o => {
                format!("Downgrade {old} → {payload} (older than installed)")
            }
            _ => format!("Installed {old} → {payload}"),
        },
    }
}

/// Maps the GUI location text box back to `TxOptions::prefix`, preserving `None`
/// when the user kept the scope's default path so `User` installs are not
/// downgraded into `InstallScope::Custom`.
fn resolve_gui_prefix(custom_prefix: &str, default_root: &Path) -> Option<PathBuf> {
    let trimmed = custom_prefix.trim();
    if trimmed.is_empty() || Path::new(trimmed) == default_root {
        None
    } else {
        Some(PathBuf::from(trimmed))
    }
}

impl WizardApp {
    fn sync_default_prefix_for_scope(&mut self) {
        let backend = native_backend();
        let paths = HostPaths::detect();
        if let Ok(root) = backend.default_install_root(self.scope, &paths) {
            self.custom_prefix = root.display().to_string();
        }
        self.refresh_discovery();
    }

    fn effective_prefix_and_root(&self) -> (Option<PathBuf>, PathBuf) {
        let backend = native_backend();
        let paths = HostPaths::detect();
        let default_root = backend.default_install_root(self.scope, &paths).ok();
        let prefix = match default_root.as_deref() {
            Some(root) => resolve_gui_prefix(&self.custom_prefix, root),
            None => {
                let trimmed = self.custom_prefix.trim();
                (!trimmed.is_empty()).then(|| PathBuf::from(trimmed))
            }
        };
        let install_root = match prefix.clone() {
            Some(p) => {
                if backend.os() == TargetOs::Macos
                    && p.extension().and_then(|e| e.to_str()) != Some("app")
                {
                    p.join("Nyx.app")
                } else {
                    p
                }
            }
            None => default_root.unwrap_or_else(|| PathBuf::from(self.custom_prefix.trim())),
        };
        (prefix, install_root)
    }

    fn refresh_discovery(&mut self) {
        let backend = native_backend();
        let paths = HostPaths::detect();
        let current_exe = std::env::current_exe().ok();
        let (prefix, install_root) = self.effective_prefix_and_root();
        self.discovered = discover_all_installations(
            prefix.as_deref(),
            current_exe.as_deref(),
            backend.as_ref(),
            &paths,
        );
        if self.selected_install_idx >= self.discovered.len() {
            self.selected_install_idx = 0;
        }
        self.is_upgrade = !self.discovered.is_empty();
        self.existing_version = self
            .discovered
            .get(self.selected_install_idx)
            .and_then(|d| d.version.clone());

        let layout = backend.resolve_layout(&install_root, self.scope, &paths);
        self.mcp_preview_exe = layout.bin_dir.join(exe_filename("nyx-mcp", backend.os()));
        let (_shadow_report, shadow_warnings) =
            collect_shadow_warnings(&layout.bin_dir, self.scope, backend.as_ref(), &paths);
        self.shadow_warnings = shadow_warnings;
    }

    fn select_discovered(&mut self, idx: usize) {
        if let Some(inst) = self.discovered.get(idx).cloned() {
            self.selected_install_idx = idx;
            self.existing_version = inst.version.clone();
            self.scope = match inst.scope {
                InstallScope::System => InstallScope::System,
                InstallScope::User | InstallScope::Custom => InstallScope::User,
            };
            self.custom_prefix = inst.install_root.display().to_string();
            let backend = native_backend();
            let paths = HostPaths::detect();
            let layout = backend.resolve_layout(&inst.install_root, self.scope, &paths);
            let (_shadow_report, shadow_warnings) =
                collect_shadow_warnings(&layout.bin_dir, self.scope, backend.as_ref(), &paths);
            self.shadow_warnings = shadow_warnings;
        }
    }

    fn workspace_validation_error(&self) -> Option<String> {
        if self.mode != WizardMode::InstallOrUpgrade || self.scope == InstallScope::System {
            return None;
        }
        let ws_trimmed = self.workspace_dir.trim();
        if ws_trimmed.is_empty() {
            return Some("Workspace folder cannot be empty.".into());
        }
        if let Err(e) = validate_workspace_dir_with(Path::new(ws_trimmed), &self.cfg_env) {
            return Some(e);
        }
        let (_, install_root) = self.effective_prefix_and_root();
        if paths_overlap(&install_root, Path::new(ws_trimmed), native_backend().os()) {
            return Some(
                "Program install folder and workspace folder cannot overlap — choose separate folders."
                    .into(),
            );
        }
        None
    }

    fn start_worker(&mut self, ctx: &egui::Context) {
        let (tx, rx) = mpsc::channel();
        self.rx = Some(rx);
        self.step = Step::Progress;
        self.progress = 0.02;
        self.progress_label = "Starting...".into();
        self.logs.clear();
        self.error = None;
        self.report = None;

        let mode = self.mode;
        let uninstall_repair = self.uninstall_repair;
        let is_upgrade = self.is_upgrade;
        let selected_hosts: Vec<String> = self
            .host_selected
            .iter()
            .filter(|&(_, &on)| on)
            .map(|(k, _)| k.clone())
            .collect();
        let connect_policy = if selected_hosts.is_empty() {
            ConnectPolicy::None
        } else {
            ConnectPolicy::Explicit(selected_hosts)
        };
        let mut opts = TxOptions::default_user();
        opts.scope = self.scope;
        opts.prefix = self.effective_prefix_and_root().0;
        let ws_trimmed = self.workspace_dir.trim();
        opts.workspace_dir = if self.scope == InstallScope::System
            || ws_trimmed.is_empty()
            || (Path::new(ws_trimmed) == Path::new(&self.default_workspace_dir)
                && !self.initial_ws_configured
                && !self.workspace_explicit)
        {
            None
        } else {
            Some(PathBuf::from(ws_trimmed))
        };
        opts.add_path = self.add_path;
        opts.desktop = self.desktop;
        opts.desktop_shortcut = self.desktop_shortcut;
        opts.file_assoc = self.file_assoc;
        opts.purge_cache = self.purge_cache;
        opts.force_terminate_procs = self.force_terminate_procs;
        opts.force_pause_queue = self.force_pause_queue;
        opts.force_foreign_symlinks = self.force_foreign_symlinks;
        opts.allow_root_user = self.allow_root_user;
        opts.connect_policy = connect_policy;
        self.cancel_calibration
            .store(false, std::sync::atomic::Ordering::Relaxed);
        opts.compute_profile = Some(self.compute_mode);
        opts.calibrate = self.run_speed_check;
        opts.cancel_calibration = Some(self.cancel_calibration.clone());
        let source = self.source.clone();
        let ctx_clone = ctx.clone();

        std::thread::spawn(move || {
            let backend = native_backend();
            let paths = HostPaths::detect();
            let inspector = OsProcessInspector;
            let mut on_prog = |p: TxProgress| {
                let _ = tx.send(WorkerMsg::Log(format!(
                    "[{}/{}] {}",
                    p.phase, p.total_phases, p.message
                )));
                let _ = tx.send(WorkerMsg::Progress(p));
                ctx_clone.request_repaint();
            };

            let res = match mode {
                WizardMode::UninstallOrRepair if !uninstall_repair => {
                    run_uninstall(&opts, backend.as_ref(), &inspector, &paths, &mut on_prog)
                }
                WizardMode::UninstallOrRepair => match source.as_deref() {
                    Some(src) => run_repair(
                        src,
                        &opts,
                        backend.as_ref(),
                        &inspector,
                        &paths,
                        &mut on_prog,
                    ),
                    None => Err(anyhow::anyhow!(
                        "no installer payload available to repair from"
                    )),
                },
                WizardMode::InstallOrUpgrade => match source.as_deref() {
                    Some(src) => {
                        let act = if is_upgrade { "upgrade" } else { "install" };
                        run_install_or_upgrade(
                            act,
                            src,
                            &opts,
                            backend.as_ref(),
                            &inspector,
                            &paths,
                            &mut on_prog,
                        )
                    }
                    None => Err(anyhow::anyhow!("no installer payload found")),
                },
            };

            let _ = tx.send(WorkerMsg::Finished(Box::new(
                res.map_err(|e| (failure_kind_of(&e), e.to_string())),
            )));
            ctx_clone.request_repaint();
        });
    }

    fn apply_theme(ctx: &egui::Context) {
        let dark = ctx.global_style().visuals.dark_mode;
        let mut vis = if dark {
            Visuals::dark()
        } else {
            Visuals::light()
        };
        vis.panel_fill = tokens::PAGE.color32(dark);
        vis.window_fill = tokens::CARD.color32(dark);
        vis.extreme_bg_color = tokens::RAISED.color32(dark);
        vis.widgets.inactive.bg_fill = tokens::CARD.color32(dark);
        vis.widgets.inactive.bg_stroke = Stroke::new(1.0, tokens::CONTROL_EDGE.color32(dark));
        vis.widgets.hovered.bg_fill = tokens::RAISED.color32(dark);
        vis.selection.bg_fill = tokens::TINT.color32(dark);
        vis.selection.stroke = Stroke::new(1.5, tokens::ACCENT.color32(dark));
        ctx.set_visuals(vis);
    }

    fn poll_worker(&mut self) {
        let Some(ref rx) = self.rx else { return };
        let mut done = false;
        while let Ok(msg) = rx.try_recv() {
            match msg {
                WorkerMsg::Progress(p) => {
                    self.progress = p.fraction;
                    self.progress_label = p.message;
                }
                WorkerMsg::Log(l) => self.logs.push(l),
                WorkerMsg::Finished(res) => {
                    match *res {
                        Ok(report) => self.report = Some(report),
                        Err(err) => self.error = Some(err),
                    }
                    self.step = Step::Done;
                    done = true;
                }
            }
        }
        if done {
            self.rx = None;
        }
    }
}

impl eframe::App for WizardApp {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        Self::apply_theme(&ctx);
        self.poll_worker();
        let dark = ctx.global_style().visuals.dark_mode;

        let card_fill = tokens::CARD.color32(dark);
        let sep = tokens::SEPARATOR.color32(dark);
        let accent = tokens::ACCENT.color32(dark);
        let on_accent = tokens::ON_ACCENT.color32(dark);
        let text_col = tokens::TEXT.color32(dark);
        let muted = tokens::MUTED.color32(dark);
        let success = tokens::SUCCESS.color32(dark);
        let danger = tokens::DANGER.color32(dark);
        let warn_bg = tokens::ACTIVITY_TINT.color32(dark);
        let warn_fg = tokens::ACTIVITY_TEXT.color32(dark);
        let ws_validation_err = self.workspace_validation_error();
        let selected_has_manifest = self
            .discovered
            .get(self.selected_install_idx)
            .is_some_and(|d| d.manifest.is_some());

        egui::Panel::top("setup_header")
            .frame(
                egui::Frame::new()
                    .fill(card_fill)
                    .inner_margin(Margin::symmetric(20, 14))
                    .stroke(Stroke::new(1.0, sep)),
            )
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("nyx").size(26.0).strong().color(accent));
                    ui.add_space(6.0);
                    let subtitle = match self.mode {
                        WizardMode::UninstallOrRepair => format!(
                            "Maintenance · v{}",
                            self.existing_version
                                .as_deref()
                                .unwrap_or(&self.source_version)
                        ),
                        WizardMode::InstallOrUpgrade if self.is_upgrade => format!(
                            "Upgrade {} → {}",
                            self.existing_version.as_deref().unwrap_or("existing"),
                            self.source_version
                        ),
                        WizardMode::InstallOrUpgrade => format!("Setup · v{}", self.source_version),
                    };
                    ui.label(RichText::new(subtitle).size(14.0).color(muted));
                });
            });

        egui::Panel::bottom("setup_footer")
            .frame(
                egui::Frame::new()
                    .fill(card_fill)
                    .inner_margin(Margin::symmetric(20, 12))
                    .stroke(Stroke::new(1.0, sep)),
            )
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.with_layout(
                        egui::Layout::right_to_left(egui::Align::Center),
                        |ui| match self.step {
                            Step::Welcome => {
                                let wants_uninstall = self.mode == WizardMode::InstallOrUpgrade
                                    && !self.discovered.is_empty()
                                    && self.existing_choice
                                        == ExistingInstallChoice::UninstallFirst
                                    && selected_has_manifest;
                                let next_label = if self.mode == WizardMode::UninstallOrRepair
                                    || wants_uninstall
                                {
                                    "Continue"
                                } else if self.is_upgrade {
                                    "Configure upgrade"
                                } else {
                                    "Configure install"
                                };
                                if ui
                                    .add(
                                        egui::Button::new(
                                            RichText::new(next_label).color(on_accent).strong(),
                                        )
                                        .fill(if wants_uninstall { danger } else { accent })
                                        .min_size(Vec2::new(130.0, 32.0)),
                                    )
                                    .clicked()
                                {
                                    if wants_uninstall {
                                        self.select_discovered(self.selected_install_idx);
                                        self.mode = WizardMode::UninstallOrRepair;
                                        self.uninstall_repair = false;
                                    }
                                    self.step = Step::Options;
                                }
                                if ui
                                    .add(
                                        egui::Button::new("Cancel").min_size(Vec2::new(80.0, 32.0)),
                                    )
                                    .clicked()
                                {
                                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                                }
                            }
                            Step::Options => {
                                let act_label = match self.mode {
                                    WizardMode::UninstallOrRepair if self.uninstall_repair => {
                                        "Repair"
                                    }
                                    WizardMode::UninstallOrRepair => "Uninstall",
                                    WizardMode::InstallOrUpgrade if self.is_upgrade => "Upgrade",
                                    WizardMode::InstallOrUpgrade => "Install",
                                };
                                let btn_fill = if self.mode == WizardMode::UninstallOrRepair
                                    && !self.uninstall_repair
                                {
                                    danger
                                } else {
                                    accent
                                };
                                if ui
                                    .add_enabled(
                                        ws_validation_err.is_none(),
                                        egui::Button::new(
                                            RichText::new(act_label).color(on_accent).strong(),
                                        )
                                        .fill(btn_fill)
                                        .min_size(Vec2::new(110.0, 32.0)),
                                    )
                                    .clicked()
                                {
                                    self.force_terminate_procs = false;
                                    self.force_pause_queue = false;
                                    self.force_foreign_symlinks = false;
                                    self.start_worker(&ctx);
                                }
                                if ui
                                    .add(egui::Button::new("Back").min_size(Vec2::new(80.0, 32.0)))
                                    .clicked()
                                {
                                    if self.mode == WizardMode::UninstallOrRepair
                                        && self.source.is_some()
                                        && self.existing_choice
                                            == ExistingInstallChoice::UninstallFirst
                                    {
                                        self.mode = WizardMode::InstallOrUpgrade;
                                    }
                                    self.step = Step::Welcome;
                                }
                            }
                            Step::Progress => {
                                ui.label(RichText::new("Working... please wait").color(muted));
                            }
                            Step::Done => {
                                if ui
                                    .add(
                                        egui::Button::new(
                                            RichText::new("Close").color(on_accent).strong(),
                                        )
                                        .fill(accent)
                                        .min_size(Vec2::new(90.0, 32.0)),
                                    )
                                    .clicked()
                                {
                                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                                }
                                if self.error.is_some()
                                    && ui
                                        .add(
                                            egui::Button::new("Back")
                                                .min_size(Vec2::new(80.0, 32.0)),
                                        )
                                        .clicked()
                                {
                                    self.error = None;
                                    self.step = Step::Options;
                                }
                                if self.error.is_none()
                                    && self.mode == WizardMode::UninstallOrRepair
                                    && self.source.is_some()
                                    && self
                                        .report
                                        .as_ref()
                                        .is_some_and(|r| r.action == "uninstall")
                                    && ui
                                        .add(
                                            egui::Button::new(format!(
                                                "Install nyx v{}",
                                                self.source_version
                                            ))
                                            .min_size(Vec2::new(140.0, 32.0)),
                                        )
                                        .clicked()
                                {
                                    self.mode = WizardMode::InstallOrUpgrade;
                                    self.existing_choice = ExistingInstallChoice::UpgradeOrReplace;
                                    self.uninstall_repair = false;
                                    self.error = None;
                                    self.report = None;
                                    self.force_terminate_procs = false;
                                    self.force_pause_queue = false;
                                    self.force_foreign_symlinks = false;
                                    self.scope = InstallScope::User;
                                    self.sync_default_prefix_for_scope();
                                    self.step = Step::Options;
                                }
                                if self.error.is_none() && self.mode == WizardMode::InstallOrUpgrade
                                {
                                    if let Some(ref rep) = self.report {
                                        let nyx_bin = native_backend()
                                            .resolve_layout(
                                                Path::new(&rep.install_root),
                                                rep.scope,
                                                &HostPaths::detect(),
                                            )
                                            .bin_dir
                                            .join(exe_filename("nyx", native_backend().os()));
                                        if nyx_bin.is_file()
                                            && ui
                                                .add(
                                                    egui::Button::new("Launch nyx")
                                                        .min_size(Vec2::new(100.0, 32.0)),
                                                )
                                                .clicked()
                                        {
                                            let _ = Command::new(&nyx_bin).spawn();
                                            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                                        }
                                    }
                                }
                            }
                        },
                    );
                });
            });

        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(tokens::PAGE.color32(dark)).inner_margin(Margin::same(20)))
            .show(ui, |ui| {
                egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| match self.step {
                    Step::Welcome => {
                        ui.label(
                            RichText::new(match self.mode {
                                WizardMode::UninstallOrRepair => "Uninstall or Repair nyx",
                                WizardMode::InstallOrUpgrade if self.is_upgrade => {
                                    "Manage or upgrade existing nyx installation"
                                }
                                WizardMode::InstallOrUpgrade => {
                                    "Finite-element photonics, phononics & electromagnetics"
                                }
                            })
                            .size(18.0)
                            .strong()
                            .color(text_col),
                        );
                        ui.add_space(10.0);

                        if self.mode == WizardMode::InstallOrUpgrade && !self.discovered.is_empty()
                        {
                            egui::Frame::new()
                                .fill(card_fill)
                                .stroke(Stroke::new(1.0, sep))
                                .corner_radius(CornerRadius::same(10))
                                .inner_margin(Margin::same(14))
                                .show(ui, |ui| {
                                    ui.set_width(ui.available_width());
                                    ui.label(
                                        RichText::new("EXISTING INSTALLATION DETECTED")
                                            .size(12.0)
                                            .strong()
                                            .color(muted),
                                    );
                                    ui.add_space(4.0);
                                    let multi = self.discovered.len() > 1;
                                    let mut picked_idx = self.selected_install_idx;
                                    for (idx, inst) in self.discovered.iter().enumerate() {
                                        let scope_name = match inst.scope {
                                            InstallScope::User => "User",
                                            InstallScope::System => "System",
                                            InstallScope::Custom => "Custom",
                                        };
                                        let ver = inst.version.as_deref().unwrap_or("unmanifested");
                                        let label = format!(
                                            "[{scope_name}] {} ({ver})",
                                            inst.install_root.display()
                                        );
                                        if multi {
                                            ui.radio_value(&mut picked_idx, idx, label);
                                        } else {
                                            ui.label(RichText::new(label).monospace().size(12.0));
                                        }
                                    }
                                    if picked_idx != self.selected_install_idx {
                                        self.select_discovered(picked_idx);
                                    }

                                    let sel_ver = self
                                        .discovered
                                        .get(self.selected_install_idx)
                                        .and_then(|d| d.version.as_deref());
                                    ui.add_space(4.0);
                                    ui.label(
                                        RichText::new(compare_versions_label(
                                            sel_ver,
                                            &self.source_version,
                                        ))
                                        .strong(),
                                    );
                                    ui.add_space(4.0);
                                    ui.radio_value(
                                        &mut self.existing_choice,
                                        ExistingInstallChoice::UpgradeOrReplace,
                                        "Upgrade or install over existing location",
                                    );
                                    if selected_has_manifest {
                                        ui.radio_value(
                                            &mut self.existing_choice,
                                            ExistingInstallChoice::UninstallFirst,
                                            "Uninstall existing installation",
                                        );
                                    } else {
                                        self.existing_choice =
                                            ExistingInstallChoice::UpgradeOrReplace;
                                        ui.label(
                                            RichText::new(
                                                "Unmanifested folder cannot be safely uninstalled automatically — choose another folder in Options or remove it manually.",
                                            )
                                            .size(12.0)
                                            .color(muted),
                                        );
                                    }
                                    ui.add_space(6.0);
                                    ui.label(
                                        RichText::new(format!(
                                            "Your projects in {} will be preserved.",
                                            self.workspace_dir
                                        ))
                                        .color(success),
                                    );
                                });
                            ui.add_space(10.0);
                        }

                        if !self.shadow_warnings.is_empty() {
                            egui::Frame::new()
                                .fill(warn_bg)
                                .stroke(Stroke::new(1.0, warn_fg))
                                .corner_radius(CornerRadius::same(10))
                                .inner_margin(Margin::same(12))
                                .show(ui, |ui| {
                                    ui.set_width(ui.available_width());
                                    ui.label(
                                        RichText::new("PATH CONFLICT WARNING")
                                            .size(12.0)
                                            .strong()
                                            .color(warn_fg),
                                    );
                                    for w in &self.shadow_warnings {
                                        ui.label(RichText::new(w).size(12.0).color(warn_fg));
                                    }
                                });
                            ui.add_space(10.0);
                        }

                        egui::Frame::new()
                            .fill(card_fill)
                            .stroke(Stroke::new(1.0, sep))
                            .corner_radius(CornerRadius::same(10))
                            .inner_margin(Margin::same(14))
                            .show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                ui.label(RichText::new("LICENSING & SOURCE").size(12.0).strong().color(muted));
                                ui.add_space(4.0);
                                ui.label(
                                    "nyx is dual licensed under GNU Affero General Public License v3.0 \
                                     (AGPL-3.0-only) or a Commercial License (LicenseRef-nyx-Commercial).",
                                );
                                ui.label(format!(
                                    "No warranty is provided (AGPL §§15-16). Corresponding Source: {CORRESPONDING_SOURCE_URL}"
                                ));
                                ui.label(
                                    RichText::new(
                                        "Includes bundled BSD-2-Clause ported solver/mesher modules \
                                         and THIRD_PARTY_NOTICES.txt.",
                                    )
                                    .size(12.0)
                                    .color(muted),
                                );
                            });

                        if self.mode == WizardMode::UninstallOrRepair {
                            ui.add_space(10.0);
                            ui.label(
                                RichText::new(format!(
                                    "Your projects in {} will NOT be deleted.",
                                    self.workspace_dir
                                ))
                                .color(success),
                            );
                        }
                    }
                    Step::Options => {
                        if self.mode == WizardMode::UninstallOrRepair {
                            egui::Frame::new()
                                .fill(card_fill)
                                .stroke(Stroke::new(1.0, sep))
                                .corner_radius(CornerRadius::same(10))
                                .inner_margin(Margin::same(14))
                                .show(ui, |ui| {
                                    ui.set_width(ui.available_width());
                                    ui.label(RichText::new("ACTION").size(12.0).strong().color(muted));
                                    ui.radio_value(&mut self.uninstall_repair, false, "Uninstall nyx from this machine");
                                    ui.radio_value(&mut self.uninstall_repair, true, "Repair / verify installed files and integrations");
                                    ui.add_space(6.0);
                                    ui.label(
                                        RichText::new(format!("Target folder: {}", self.custom_prefix))
                                            .monospace()
                                            .size(12.0)
                                            .color(muted),
                                    );
                                    ui.add_space(6.0);
                                    ui.label(
                                        RichText::new(format!(
                                            "Your simulations and workflows in {} will NOT be deleted.",
                                            self.workspace_dir
                                        ))
                                        .color(success)
                                        .strong(),
                                    );
                                    if !self.uninstall_repair {
                                        ui.add_space(6.0);
                                        ui.checkbox(
                                            &mut self.purge_cache,
                                            "Clear temporary cache (%TEMP%/nyx-*) & solve_history.jsonl (--purge-cache)",
                                        );
                                    }
                                });
                            return;
                        }

                        egui::Frame::new()
                            .fill(card_fill)
                            .stroke(Stroke::new(1.0, sep))
                            .corner_radius(CornerRadius::same(10))
                            .inner_margin(Margin::same(14))
                            .show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                ui.label(RichText::new("INSTALL LOCATION").size(12.0).strong().color(muted));
                                ui.horizontal(|ui| {
                                    let prev_scope = self.scope;
                                    ui.radio_value(&mut self.scope, InstallScope::User, "Current user (recommended)");
                                    ui.radio_value(&mut self.scope, InstallScope::System, "All users (requires Admin/root)");
                                    if self.scope != prev_scope {
                                        self.sync_default_prefix_for_scope();
                                    }
                                });
                                ui.horizontal(|ui| {
                                    let edit_w = (ui.available_width() - 96.0).max(200.0);
                                    if ui
                                        .add(
                                            egui::TextEdit::singleline(&mut self.custom_prefix)
                                                .desired_width(edit_w),
                                        )
                                        .changed()
                                    {
                                        self.refresh_discovery();
                                    }
                                    if ui.button("Browse...").clicked() {
                                        if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                                            self.custom_prefix =
                                                choose_install_prefix(&dir, native_backend().os())
                                                    .display()
                                                    .to_string();
                                            self.refresh_discovery();
                                        }
                                    }
                                });
                            });
                        ui.add_space(10.0);

                        egui::Frame::new()
                            .fill(card_fill)
                            .stroke(Stroke::new(1.0, sep))
                            .corner_radius(CornerRadius::same(10))
                            .inner_margin(Margin::same(14))
                            .show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                ui.label(RichText::new("WORKSPACE FOLDER (PROJECTS & RUNS)").size(12.0).strong().color(muted));
                                if self.scope == InstallScope::System {
                                    ui.label(
                                        RichText::new(
                                            "Per-user workspace location is not modified by a system-wide install. Each user can configure it in nyx Settings.",
                                        )
                                        .size(12.0)
                                        .color(muted),
                                    );
                                } else {
                                    ui.horizontal(|ui| {
                                        let edit_w = (ui.available_width() - 96.0).max(200.0);
                                        if ui
                                            .add(
                                                egui::TextEdit::singleline(&mut self.workspace_dir)
                                                    .desired_width(edit_w),
                                            )
                                            .changed()
                                        {
                                            self.workspace_explicit = true;
                                        }
                                        if ui.button("Browse...").clicked() {
                                            if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                                                self.workspace_dir = dir.display().to_string();
                                                self.workspace_explicit = true;
                                            }
                                        }
                                    });
                                    ui.horizontal(|ui| {
                                        ui.label(
                                            RichText::new("Where projects, simulations, and queue runs are saved.")
                                                .size(12.0)
                                                .color(muted),
                                        );
                                        if Path::new(self.workspace_dir.trim())
                                            != Path::new(&self.default_workspace_dir)
                                            && ui.small_button("Reset to default").clicked()
                                        {
                                            self.workspace_dir = self.default_workspace_dir.clone();
                                            self.workspace_explicit = self.initial_ws_configured;
                                        }
                                    });
                                    if let Some(ref err) = ws_validation_err {
                                        ui.label(RichText::new(err).size(12.0).color(danger));
                                    }
                                }
                            });
                        ui.add_space(10.0);

                        egui::Frame::new()
                            .fill(card_fill)
                            .stroke(Stroke::new(1.0, sep))
                            .corner_radius(CornerRadius::same(10))
                            .inner_margin(Margin::same(14))
                            .show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                ui.label(RichText::new("INTEGRATIONS").size(12.0).strong().color(muted));
                                ui.checkbox(&mut self.add_path, "Add nyx commands to PATH");
                                ui.checkbox(&mut self.desktop, "Create Start Menu / application launcher entry");
                                ui.checkbox(
                                    &mut self.file_assoc,
                                    "Register file associations (.nyx, .nys default; Open With for .nyx.json, .h5)",
                                );
                                #[cfg(windows)]
                                ui.checkbox(&mut self.desktop_shortcut, "Create Desktop shortcut");
                            });
                        ui.add_space(10.0);

                        egui::Frame::new()
                            .fill(card_fill)
                            .stroke(Stroke::new(1.0, sep))
                            .corner_radius(CornerRadius::same(10))
                            .inner_margin(Margin::same(14))
                            .show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                ui.label(
                                    RichText::new("PERFORMANCE & SYSTEM SETUP")
                                        .size(12.0)
                                        .strong()
                                        .color(muted),
                                );
                                ui.add_space(4.0);
                                ui.label(
                                    RichText::new(nyx_store::hardware::format_hardware_summary(&self.hw))
                                        .size(12.5)
                                        .color(text_col),
                                );
                                ui.add_space(6.0);
                                if self.scope == InstallScope::System {
                                    ui.label(
                                        RichText::new(
                                            "System-wide installs leave each user's performance profile automatic; adjust later in Nyx Settings.",
                                        )
                                        .size(12.0)
                                        .color(muted),
                                    );
                                } else {
                                    for (mode, title) in [
                                        (nyx_store::compute::ComputeMode::Interactive, "Keep PC Smooth"),
                                        (nyx_store::compute::ComputeMode::Balanced, "Balanced (Recommended)"),
                                        (nyx_store::compute::ComputeMode::Dedicated, "Max Performance"),
                                    ] {
                                        ui.radio_value(&mut self.compute_mode, mode, title);
                                        ui.horizontal(|ui| {
                                            ui.add_space(22.0);
                                            ui.label(RichText::new(mode.description()).size(11.5).color(muted));
                                        });
                                    }
                                    ui.add_space(4.0);
                                    ui.label(
                                        RichText::new(preview_plan_sentence(&self.hw, self.compute_mode))
                                            .size(12.0)
                                            .color(text_col),
                                    );
                                    ui.add_space(4.0);
                                    ui.checkbox(
                                        &mut self.run_speed_check,
                                        "Run a 2-second speed check after installing to tune Nyx for this PC",
                                    );
                                }
                            });
                        ui.add_space(10.0);

                        egui::Frame::new()
                            .fill(card_fill)
                            .stroke(Stroke::new(1.0, sep))
                            .corner_radius(CornerRadius::same(10))
                            .inner_margin(Margin::same(14))
                            .show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                ui.label(RichText::new("AI HOSTS (MCP SERVER)").size(12.0).strong().color(muted));
                                for (id, name, status, _cfg) in &self.host_rows {
                                    match status {
                                        Status::Unreadable { why } => {
                                            ui.horizontal(|ui| {
                                                ui.add_enabled(false, egui::Checkbox::new(&mut false, format!("{name} (custom/commented JSON)")));
                                                if ui.small_button("Copy JSON snippet").on_hover_text(why).clicked() {
                                                    let snip = connect_hook::status_label(status);
                                                    let _ = snip;
                                                    let text = nyx_connect::snippet(&plain_path(self.mcp_preview_exe.clone()));
                                                    ui.ctx().copy_text(text.clone());
                                                    self.copied_snippet = Some(format!("Copied MCP snippet for {name}"));
                                                }
                                            });
                                        }
                                        Status::NotInstalled => {
                                            if let Some(val) = self.host_selected.get_mut(id) {
                                                ui.checkbox(val, format!("{name} (not detected)"));
                                            }
                                        }
                                        _ => {
                                            if let Some(val) = self.host_selected.get_mut(id) {
                                                ui.checkbox(val, format!("{name} ({})", connect_hook::status_label(status)));
                                            }
                                        }
                                    }
                                }
                                if let Some(msg) = &self.copied_snippet {
                                    ui.label(RichText::new(msg).color(success).size(12.0));
                                }
                            });
                    }
                    Step::Progress => {
                        ui.label(RichText::new(&self.progress_label).strong().color(text_col));
                        ui.add_space(8.0);
                        ui.add(egui::ProgressBar::new(self.progress).show_percentage());
                        if self.progress_label.contains("memory speed") {
                            ui.add_space(6.0);
                            ui.horizontal(|ui| {
                                if ui.small_button("Skip speed check").clicked() {
                                    self.cancel_calibration
                                        .store(true, std::sync::atomic::Ordering::Relaxed);
                                }
                                ui.label(
                                    RichText::new("Automatic system defaults will be kept.")
                                        .size(12.0)
                                        .color(muted),
                                );
                            });
                        }
                        ui.add_space(8.0);
                        ui.checkbox(&mut self.show_logs, "Show transaction log");
                        if self.show_logs {
                            egui::ScrollArea::vertical().max_height(200.0).show(ui, |ui| {
                                for line in &self.logs {
                                    ui.label(RichText::new(line).monospace().size(12.0).color(muted));
                                }
                            });
                        }
                    }
                    Step::Done => {
                        if let Some((kind, err)) = self.error.clone() {
                            ui.label(
                                RichText::new("Operation did not complete")
                                    .size(18.0)
                                    .strong()
                                    .color(danger),
                            );
                            ui.add_space(6.0);
                            ui.label(RichText::new(&err).monospace().color(danger));
                            ui.add_space(10.0);

                            egui::Frame::new()
                                .fill(card_fill)
                                .stroke(Stroke::new(1.0, sep))
                                .corner_radius(CornerRadius::same(10))
                                .inner_margin(Margin::same(14))
                                .show(ui, |ui| {
                                    ui.set_width(ui.available_width());
                                    ui.label(
                                        RichText::new("RECOVERY OPTIONS")
                                            .size(12.0)
                                            .strong()
                                            .color(muted),
                                    );
                                    ui.add_space(4.0);
                                    match kind {
                                        TxFailureKind::RunningProcesses(ref procs) => {
                                            for p in procs {
                                                ui.label(
                                                    RichText::new(format!(
                                                        "• pid {} ({}) — {}",
                                                        p.pid,
                                                        p.name,
                                                        p.exe_path.display()
                                                    ))
                                                    .size(12.0)
                                                    .color(muted),
                                                );
                                            }
                                            ui.add_space(6.0);
                                            if ui.button("Close running nyx & retry").clicked() {
                                                self.force_terminate_procs = true;
                                                self.start_worker(&ctx);
                                            }
                                        }
                                        TxFailureKind::BusySharedQueue {
                                            ref workspace,
                                            open_items,
                                            active_runner,
                                        } => {
                                            ui.label(
                                                RichText::new(format!(
                                                    "Shared queue in {} has {open_items} open item(s) (active runner: {active_runner}).",
                                                    workspace.display()
                                                ))
                                                .size(12.0)
                                                .color(muted),
                                            );
                                            ui.add_space(6.0);
                                            if ui.button("Pause queue & retry").clicked() {
                                                self.force_pause_queue = true;
                                                self.start_worker(&ctx);
                                            }
                                        }
                                        TxFailureKind::AnotherInstallerRunning {
                                            pid,
                                            ref lock_path,
                                        } => {
                                            ui.label(
                                                RichText::new(format!(
                                                    "Lock held by pid {pid} ({}). Wait for it to exit and retry.",
                                                    lock_path.display()
                                                ))
                                                .size(12.0)
                                                .color(muted),
                                            );
                                            ui.add_space(6.0);
                                            if ui.button("Retry").clicked() {
                                                self.start_worker(&ctx);
                                            }
                                        }
                                        TxFailureKind::ElevationRequired => {
                                            if self.scope == InstallScope::System {
                                                if ui.button("Switch to Current user").clicked() {
                                                    self.scope = InstallScope::User;
                                                    self.sync_default_prefix_for_scope();
                                                    self.error = None;
                                                    self.step = Step::Options;
                                                }
                                                ui.add_space(6.0);
                                            }
                                            let setup_exe = std::env::current_exe()
                                                .unwrap_or_else(|_| PathBuf::from("nyx-setup"));
                                            let (pref, _) = self.effective_prefix_and_root();
                                            let cmd = format_elevation_command_for(
                                                &setup_exe,
                                                self.mode,
                                                self.uninstall_repair,
                                                self.scope,
                                                pref.as_deref(),
                                                native_backend().os(),
                                            );
                                            ui.label(
                                                RichText::new("Or run elevated from a terminal:")
                                                    .size(12.0)
                                                    .color(muted),
                                            );
                                            ui.horizontal(|ui| {
                                                let mut cmd_view = cmd.clone();
                                                let w = (ui.available_width() - 120.0).max(200.0);
                                                ui.add(
                                                    egui::TextEdit::singleline(&mut cmd_view)
                                                        .desired_width(w)
                                                        .font(egui::TextStyle::Monospace),
                                                );
                                                if ui.button("Copy command").clicked() {
                                                    ctx.copy_text(cmd);
                                                    self.copied_snippet =
                                                        Some("Copied elevation command".into());
                                                }
                                            });
                                            if let Some(ref msg) = self.copied_snippet {
                                                ui.label(RichText::new(msg).color(success).size(12.0));
                                            }
                                        }
                                        TxFailureKind::NonEmptyTargetDir(_)
                                        | TxFailureKind::WorkspaceOverlap { .. } => {
                                            ui.label(
                                                RichText::new(
                                                    "Go back to Options to choose a different folder.",
                                                )
                                                .size(12.0)
                                                .color(muted),
                                            );
                                            ui.add_space(6.0);
                                            if ui.button("Change folder").clicked() {
                                                self.error = None;
                                                self.step = Step::Options;
                                            }
                                        }
                                        TxFailureKind::ForeignSymlink(ref link) => {
                                            ui.label(
                                                RichText::new(format!(
                                                    "Conflicting symlink at {}",
                                                    link.display()
                                                ))
                                                .size(12.0)
                                                .color(muted),
                                            );
                                            ui.add_space(6.0);
                                            if ui.button("Replace conflicting launcher & retry").clicked() {
                                                self.force_foreign_symlinks = true;
                                                self.start_worker(&ctx);
                                            }
                                        }
                                        TxFailureKind::Integrity | TxFailureKind::Other => {
                                            ui.label(
                                                RichText::new(
                                                    "Click Back to adjust your choices or Close to exit.",
                                                )
                                                .size(12.0)
                                                .color(muted),
                                            );
                                        }
                                    }
                                });
                        } else if let Some(ref rep) = self.report {
                            ui.label(
                                RichText::new(format!("nyx {} finished cleanly", rep.action))
                                    .size(18.0)
                                    .strong()
                                    .color(success),
                            );
                            ui.add_space(8.0);
                            let done_summary = crate::platform::compute_install_summary_paths(
                                native_backend().os(),
                                Path::new(&rep.install_root),
                                rep.scope,
                                &HostPaths::detect(),
                                (!self.workspace_dir.trim().is_empty())
                                    .then(|| Path::new(self.workspace_dir.trim())),
                            );
                            ui.label(RichText::new(format!("Program: {}", rep.install_root)).monospace());
                            ui.label(
                                RichText::new(format!(
                                    "Executable: {}",
                                    done_summary.executable.display()
                                ))
                                .monospace(),
                            );
                            ui.label(
                                RichText::new(format!(
                                    "Materials library: {}",
                                    done_summary.bundled_materials.display()
                                ))
                                .monospace(),
                            );
                            if let Some(ref ws_mat) = done_summary.workspace_materials {
                                ui.label(
                                    RichText::new(format!(
                                        "Workspace materials: {}",
                                        ws_mat.display()
                                    ))
                                    .monospace(),
                                );
                            }
                            if rep.scope != InstallScope::System {
                                ui.label(
                                    RichText::new(format!("Workspace: {}", self.workspace_dir))
                                        .monospace(),
                                );
                                ui.label(
                                    RichText::new(format!(
                                        "Performance profile: {}",
                                        self.compute_mode.label()
                                    ))
                                    .size(12.5)
                                    .color(text_col),
                                );
                                if let Some(cal) = rep
                                    .doctor_checks
                                    .iter()
                                    .find(|c| c.name == "compute_calibration")
                                {
                                    ui.label(
                                        RichText::new(format!("Speed check: {}", cal.detail))
                                            .size(12.0)
                                            .color(muted),
                                    );
                                }
                                if self.hw.power_source
                                    == nyx_store::hardware::PowerSource::Battery
                                {
                                    ui.label(
                                        RichText::new("Note: on battery power — Nyx will re-check memory speed automatically next time it sits idle on AC power.")
                                            .size(12.0)
                                            .color(muted),
                                    );
                                }
                            }
                            if !rep.warnings.is_empty() {
                                ui.add_space(8.0);
                                egui::Frame::new()
                                    .fill(warn_bg)
                                    .stroke(Stroke::new(1.0, warn_fg))
                                    .corner_radius(CornerRadius::same(10))
                                    .inner_margin(Margin::same(10))
                                    .show(ui, |ui| {
                                        ui.set_width(ui.available_width());
                                        for w in &rep.warnings {
                                            ui.label(RichText::new(w).size(12.0).color(warn_fg));
                                        }
                                    });
                            }
                            for h in &rep.ai_hosts {
                                if h.action == "connected" || h.action == "disconnected" {
                                    ui.label(format!("  • {}: {}", h.id, h.action));
                                }
                            }
                            for next in &rep.next_steps {
                                ui.label(RichText::new(next).color(muted));
                            }
                        }
                    }
                });
            });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolve_gui_prefix_keeps_default_user_scope_intact() {
        let default_user = PathBuf::from("/home/alice/.local/share/nyx");
        let mut opts = TxOptions::default_user();
        opts.scope = InstallScope::User;
        opts.prefix = resolve_gui_prefix("/home/alice/.local/share/nyx", &default_user);
        assert_eq!(opts.prefix, None);
        assert_eq!(opts.effective_scope(), InstallScope::User);

        opts.prefix = resolve_gui_prefix("   ", &default_user);
        assert_eq!(opts.prefix, None);
        assert_eq!(opts.effective_scope(), InstallScope::User);

        opts.prefix = resolve_gui_prefix("/opt/custom/nyx", &default_user);
        assert_eq!(opts.prefix, Some(PathBuf::from("/opt/custom/nyx")));
        assert_eq!(opts.effective_scope(), InstallScope::Custom);
    }

    #[test]
    fn choose_install_prefix_avoids_double_nyx_and_detects_existing_tree() {
        assert_eq!(
            choose_install_prefix_for(Path::new("/opt/tools"), "nyx"),
            PathBuf::from("/opt/tools/nyx")
        );
        assert_eq!(
            choose_install_prefix_for(Path::new("/opt/tools/nyx"), "nyx"),
            PathBuf::from("/opt/tools/nyx")
        );
        assert_eq!(
            choose_install_prefix_for(Path::new("C:/Apps/NYX"), "nyx.exe"),
            PathBuf::from("C:/Apps/NYX")
        );
    }

    #[test]
    fn format_elevation_command_handles_windows_and_unix() {
        let win_cmd = format_elevation_command_for(
            Path::new("C:\\Users\\Alice Smith\\nyx-setup.exe"),
            WizardMode::InstallOrUpgrade,
            false,
            InstallScope::System,
            None,
            TargetOs::Windows,
        );
        assert!(win_cmd.starts_with("& \""));
        assert!(win_cmd.contains("install --system --cli"));

        let lin_cmd = format_elevation_command_for(
            Path::new("/tmp/nyx-setup"),
            WizardMode::UninstallOrRepair,
            false,
            InstallScope::System,
            None,
            TargetOs::Linux,
        );
        assert_eq!(lin_cmd, "sudo /tmp/nyx-setup uninstall --system --cli");
    }

    #[test]
    fn preview_plan_sentence_is_plain_english_and_jargon_free() {
        let hw = nyx_store::hardware::probe_hardware();
        for mode in [
            nyx_store::compute::ComputeMode::Interactive,
            nyx_store::compute::ComputeMode::Balanced,
            nyx_store::compute::ComputeMode::Dedicated,
        ] {
            let line = preview_plan_sentence(&hw, mode);
            assert!(!line.is_empty());
            assert!(!line.contains("bw_knee"));
            assert!(!line.contains("factor_threads"));
            assert!(!line.contains("Kingman"));
        }
    }
}
