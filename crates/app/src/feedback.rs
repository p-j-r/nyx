// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Feedback while editing, while a result arrives (productivity plan P3, ADR 92), and the opt-in
//! two-tier privacy-minimal user Feedback Collector (`SessionSignals`, `FeedbackForm`, `Sheet::Feedback`).
//!
//! For edit feedback: the project checked with the edits that are not applied yet, the size and cost of
//! those edits from a trial mesh, and the polarization of a new result computed beside the frame. Everything
//! answers a person's edit with a value or a line of text: it starts no mesh build, no solve, no job and no
//! run, and it never replaces the mesh or the results the window shows (`editing_every_form_starts_nothing`).
//!
//! The trial mesh runs on a thread of its own, after the edit has rested for `REST`, and only for models whose
//! mesh is cheap (the engine refuses the others). When one takes longer than `SLOW` the window stops previewing
//! by itself and says so, until the person asks.
//!
//! For user feedback: `SessionSignals` tracks coarse in-RAM friction counts only (never written to disk, never
//! sent automatically, zero paths/PII/raw error text), and `FeedbackForm` opens only on explicit user click
//! with a live read-only preview of every character before sharing.

use crate::app::{App, Msg};
use crate::kit::{self, State};
use crate::shell::Page;
use crate::state::Tab;
use crate::theme;
use eframe::egui::{self, RichText, Ui};
use nyx_engine::preview::SizePreview;
use std::collections::VecDeque;
use std::fmt::Write as _;
use std::time::{Duration, Instant};

/// An edit rests this long before a trial mesh is made of it.
pub const REST: Duration = Duration::from_millis(200);
/// A trial mesh that takes longer than this (seconds) turns the automatic preview off: the rule of plan question 2 (about 100 ms).
pub const SLOW: f64 = 0.1;

/// What the size line shows.
#[derive(Clone, Debug, Default)]
pub enum SizeView {
    /// nothing asked for yet
    #[default]
    None,
    /// a trial mesh is running
    Pending,
    Ready(SizePreview),
    /// the engine does not preview this model (the reason in words)
    Refused(String),
    /// the last trial mesh took `SLOW` or more; previewing waits for the person
    Slow(f64),
}

/// The state of the feedback for the edits in the Geometry tab.
#[derive(Default)]
pub struct Feedback {
    /// the first problem of the project with the edits in place (`Engine::check_edits`), in words
    pub problem: Option<String>,
    pub size: SizeView,
    /// a trial mesh is wanted for the edit as it is now once this time has passed
    due: Option<Instant>,
    /// counts the edits; an answer for an older count is dropped
    pub(crate) generation: u64,
    /// previewing was turned off by a slow mesh; the person turns it on again
    paused: bool,
    /// the edits as they were first seen after a project was adopted have had their first check
    seeded: bool,
    /// a trial mesh that takes this many seconds is "slow" (`SLOW` when `None`); tests set it so that the answer does not depend on how busy the machine is
    pub(crate) slow_limit: Option<f64>,
}

impl Feedback {
    /// True while a debounced edit-check timer or background trial-mesh job is still active.
    pub fn is_busy(&self) -> bool {
        self.due.is_some() || matches!(self.size, SizeView::Pending)
    }

    #[cfg(test)]
    pub(crate) fn due_is_none(&self) -> bool {
        self.due.is_none()
    }

    /// A project was adopted (loaded, new, an example): the edits are the project's own, ask again.
    pub fn reset(&mut self) {
        *self = Feedback {
            generation: self.generation + 1,
            slow_limit: self.slow_limit,
            ..Default::default()
        };
    }
}

impl App {
    /// The edits of the Geometry tab changed (or were seen for the first time): check them at once, and ask for a trial mesh once they rest.
    pub fn edits_changed(&mut self, ctx: &egui::Context) {
        let f = &mut self.feedback;
        f.generation += 1;
        f.seeded = true;
        f.problem = self
            .engine
            .check_edits(&self.geom_edit, &self.mesh_edit)
            .err()
            .map(|e| e.to_string());
        if f.problem.is_some() {
            f.size = SizeView::None;
            f.due = None;
            return;
        }
        if f.paused {
            return;
        }
        f.size = SizeView::Pending;
        f.due = Some(Instant::now() + REST);
        ctx.request_repaint_after(REST);
    }

    /// Called every frame the Geometry tab is drawn: the first look at a project's edits, and the trial mesh when an edit has rested.
    pub fn feedback_tick(&mut self, ctx: &egui::Context) {
        if !self.feedback.seeded {
            self.edits_changed(ctx);
        }
        let Some(due) = self.feedback.due else { return };
        if Instant::now() < due {
            ctx.request_repaint_after(due - Instant::now());
            return;
        }
        self.feedback.due = None;
        self.start_size_preview();
    }

    /// Starts the trial mesh of the edits on its own thread (also what the "Estimate size" button does after a slow one).
    pub fn start_size_preview(&mut self) {
        let task = match self
            .engine
            .size_preview(self.geom_edit.clone(), self.mesh_edit.clone())
        {
            Ok(t) => t,
            Err(e) => {
                self.feedback.size = SizeView::Refused(e.to_string());
                return;
            }
        };
        let generation = self.feedback.generation;
        self.feedback.size = SizeView::Pending;
        let (tx, ctx) = (self.tx.clone(), self.ctx.clone());
        std::thread::spawn(move || {
            let out = task.run().map_err(|e| e.to_string());
            let _ = tx.send((generation, Msg::Size(out)));
            ctx.request_repaint();
        });
    }

    /// An answer of a trial mesh came back.
    pub fn take_size(&mut self, generation: u64, out: Result<SizePreview, String>) {
        if generation != self.feedback.generation {
            return; // the edit moved on; its own answer is on the way
        }
        self.feedback.size = match out {
            Ok(p) if p.mesh_seconds >= self.feedback.slow_limit.unwrap_or(SLOW) => {
                self.feedback.paused = true;
                SizeView::Slow(p.mesh_seconds)
            }
            Ok(p) => SizeView::Ready(p),
            Err(e) => SizeView::Refused(e),
        };
    }

    /// The polarization of the result that was just taken, computed beside the frame and handed back through the window's channel.
    pub fn start_polarization(&mut self, physics: &str) {
        let Some((result, task)) = self.engine.polarization_task(physics) else {
            return;
        };
        let (tx, ctx, physics) = (self.tx.clone(), self.ctx.clone(), physics.to_string());
        std::thread::spawn(move || {
            let analysis = task().map_err(|e| e.to_string());
            let _ = tx.send((
                0,
                Msg::Polarization {
                    physics,
                    result,
                    analysis,
                },
            ));
            ctx.request_repaint();
        });
    }

    /// The analysis arrived: it belongs to the result view that holds the very result it was made from, if that is still on screen.
    pub fn take_polarization(
        &mut self,
        physics: &str,
        result: &std::sync::Arc<nyx_engine::facade::physics::SolveResult>,
        analysis: Result<nyx_engine::analysis::ModeAnalysis, String>,
    ) {
        let Some(rv) = self.results.iter_mut().find(|r| {
            r.physics.as_deref() == Some(physics) && std::sync::Arc::ptr_eq(&r.result, result)
        }) else {
            return;
        };
        match analysis {
            Ok(a) => rv.analysis = Some(a),
            Err(e) => self.status = format!("Polarization: {e}"),
        }
    }

    /// The problem line and the size line above the Build mesh button.
    pub fn feedback_lines(&mut self, ui: &mut Ui) {
        let mut ask = false;
        let problem = self.feedback.problem.clone();
        let geom_err = self.geom_ui.error().map(str::to_string);
        let size = self.feedback.size.clone();
        ui.vertical(|ui| {
            ui.set_width(ui.available_width());
            let wrapped = |ui: &mut Ui, text: RichText| ui.add(egui::Label::new(text).wrap());
            if let Some(p) = problem {
                status_failed(ui, format!("Problem: {p}"));
                return;
            }
            if let Some(e) = geom_err {
                status_failed(ui, format!("Geometry: {e}"));
                return;
            }
            let muted = |ui: &Ui, t: String| kit::muted(ui, t).size(12.5);
            match size {
                SizeView::None | SizeView::Pending => {
                    wrapped(ui, muted(ui, "Counting cells…".into()));
                }
                SizeView::Refused(why) => {
                    wrapped(ui, muted(ui, format!("No size preview: {why}")));
                }
                SizeView::Slow(s) => {
                    ui.horizontal_wrapped(|ui| {
                        wrapped(
                            ui,
                            muted(
                                ui,
                                format!(
                                    "The trial mesh took {}: the preview waits for you.",
                                    crate::fmt::seconds(s)
                                ),
                            ),
                        );
                        ask = ui.small_button("Estimate size").clicked();
                    });
                }
                SizeView::Ready(p) => {
                    wrapped(ui, RichText::new(size_line(&p)).size(12.5));
                    wrapped(ui, muted(ui, cost_line(&p)));
                }
            }
        });
        if ask {
            self.feedback.paused = false;
            self.start_size_preview();
        }
    }
}

fn status_failed(ui: &mut Ui, label: String) {
    let color = crate::theme::danger(ui.ctx());
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 6.0;
        kit::glyph(ui, State::Failed);
        ui.add(egui::Label::new(RichText::new(label).color(color)).wrap());
    });
}

/// "About 2,442 cells, 2D".
pub fn size_line(p: &SizePreview) -> String {
    format!(
        "About {} cells, {}D (a trial mesh of these settings, not built)",
        group(p.cells),
        p.dim
    )
}

/// What a solve of that size costs on this machine, from its own history, or why there is no number.
pub fn cost_line(p: &SizePreview) -> String {
    match &p.estimate {
        None => "No cost estimate yet: it needs two earlier solves of different sizes.".into(),
        Some(e) => {
            let mut s = format!(
                "A solve needs about {} of memory",
                crate::fmt::si(e.bytes as f64, "B")
            );
            if let Some(t) = e.seconds {
                s += &format!(" and about {}", crate::fmt::seconds(t));
            }
            s += &format!(" (from {}", crate::fmt::plural(e.runs, "earlier solve"));
            if e.extrapolated {
                s += ", beyond the sizes seen";
            }
            s + ")"
        }
    }
}

/// 2442 as "2,442".
fn group(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

// ------------------------------------------------------------------------------------------------------ user feedback collector

/// Base URL for the client-side Yakforms feedback page (parameters are passed in `#fragment` only).
pub const YAKFORMS_FEEDBACK_URL: &str = "https://nyxart.org/feedback/";
/// GitHub Issues new-issue endpoint for feedback submissions.
pub const GITHUB_ISSUE_BASE_URL: &str = "https://github.com/p-j-r/nyx/issues/new";
/// Maximum total URL length for pre-filled GitHub issue links.
pub const MAX_GITHUB_ISSUE_URL_LEN: usize = 3500;
/// Maximum number of recent coarse static error labels kept in RAM.
const MAX_RECENT_ERROR_KINDS: usize = 5;

/// In-RAM anonymous session friction counters.
///
/// Never written to disk, never transmitted automatically, and never stores raw error strings,
/// file paths, project titles, or personal data.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SessionSignals {
    pub tab_switches: u32,
    pub undo_count: u32,
    pub cancelled_jobs: u32,
    pub mesh_errors: u32,
    pub solve_errors: u32,
    pub script_check_errors: u32,
    pub script_run_errors: u32,
    pub validation_errors: u32,
    pub slow_frames: u32,
    pub recent_error_kinds: VecDeque<&'static str>,
}

impl SessionSignals {
    pub fn record_tab_switch(&mut self) {
        self.tab_switches = self.tab_switches.saturating_add(1);
    }

    pub fn record_undo(&mut self) {
        self.undo_count = self.undo_count.saturating_add(1);
    }

    pub fn record_cancel(&mut self) {
        self.cancelled_jobs = self.cancelled_jobs.saturating_add(1);
    }

    pub fn record_mesh_error(&mut self) {
        self.mesh_errors = self.mesh_errors.saturating_add(1);
        self.push_error_kind("mesh_build");
    }

    pub fn record_solve_error(&mut self) {
        self.solve_errors = self.solve_errors.saturating_add(1);
        self.push_error_kind("solver");
    }

    pub fn record_script_check_error(&mut self) {
        self.script_check_errors = self.script_check_errors.saturating_add(1);
        self.push_error_kind("script_check");
    }

    pub fn record_script_run_error(&mut self) {
        self.script_run_errors = self.script_run_errors.saturating_add(1);
        self.push_error_kind("script_run");
    }

    pub fn record_validation_error(&mut self) {
        self.validation_errors = self.validation_errors.saturating_add(1);
        self.push_error_kind("validation");
    }

    pub fn record_slow_frame(&mut self) {
        self.slow_frames = self.slow_frames.saturating_add(1);
    }

    pub fn push_error_kind(&mut self, kind: &'static str) {
        if self.recent_error_kinds.len() >= MAX_RECENT_ERROR_KINDS {
            self.recent_error_kinds.pop_front();
        }
        self.recent_error_kinds.push_back(kind);
    }
}

/// Tier 1 quick-pulse mood chips.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mood {
    Smooth,
    SmallFriction,
    Confusing,
    Slow,
    Bug,
    Idea,
}

impl Mood {
    pub const ALL: [Mood; 6] = [
        Mood::Smooth,
        Mood::SmallFriction,
        Mood::Confusing,
        Mood::Slow,
        Mood::Bug,
        Mood::Idea,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Mood::Smooth => "Smooth",
            Mood::SmallFriction => "Small friction",
            Mood::Confusing => "Confusing",
            Mood::Slow => "Slow",
            Mood::Bug => "Bug",
            Mood::Idea => "Idea",
        }
    }

    pub fn slug(self) -> &'static str {
        match self {
            Mood::Smooth => "smooth",
            Mood::SmallFriction => "small_friction",
            Mood::Confusing => "confusing",
            Mood::Slow => "slow",
            Mood::Bug => "bug",
            Mood::Idea => "idea",
        }
    }
}

/// Tier 2 multi-select area chips.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FeedbackArea {
    Geometry,
    Materials,
    Meshing,
    PhysicsSolver,
    ScriptEditor,
    ResultsPlots,
    InstallAiMcp,
}

impl FeedbackArea {
    pub const ALL: [FeedbackArea; 7] = [
        FeedbackArea::Geometry,
        FeedbackArea::Materials,
        FeedbackArea::Meshing,
        FeedbackArea::PhysicsSolver,
        FeedbackArea::ScriptEditor,
        FeedbackArea::ResultsPlots,
        FeedbackArea::InstallAiMcp,
    ];

    pub fn label(self) -> &'static str {
        match self {
            FeedbackArea::Geometry => "Geometry",
            FeedbackArea::Materials => "Materials",
            FeedbackArea::Meshing => "Meshing",
            FeedbackArea::PhysicsSolver => "Physics & Solver",
            FeedbackArea::ScriptEditor => "Script editor",
            FeedbackArea::ResultsPlots => "Results & Plots",
            FeedbackArea::InstallAiMcp => "Install / AI MCP",
        }
    }
}

/// Coarse, privacy-safe environment snapshot collected only when the user opens Feedback.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FeedbackContext {
    pub app_version: String,
    pub os: &'static str,
    pub arch: &'static str,
    pub compute_feature: &'static str,
    pub theme: String,
    pub contrast: String,
    pub scale: String,
    pub active_page: &'static str,
    pub active_tab: &'static str,
    pub physics_kind: Option<String>,
    pub study_kind: Option<String>,
    pub dim_label: Option<&'static str>,
}

/// State of the two-tier `Sheet::Feedback` modal.
#[derive(Clone, Debug)]
pub struct FeedbackForm {
    pub mood: Option<Mood>,
    pub quick_note: String,
    pub areas: Vec<FeedbackArea>,
    pub trying_to_do: String,
    pub hesitation: String,
    pub include_app_os: bool,
    pub include_signals: bool,
    pub include_physics: bool,
    pub status_msg: Option<String>,
}

impl Default for FeedbackForm {
    fn default() -> Self {
        Self {
            mood: None,
            quick_note: String::new(),
            areas: Vec::new(),
            trying_to_do: String::new(),
            hesitation: String::new(),
            include_app_os: true,
            include_signals: true,
            include_physics: false,
            status_msg: None,
        }
    }
}

impl FeedbackForm {
    fn toggle_area(&mut self, area: FeedbackArea) {
        if let Some(pos) = self.areas.iter().position(|&a| a == area) {
            self.areas.remove(pos);
        } else {
            self.areas.push(area);
        }
    }

    /// Formats the exact previewed markdown payload (zero paths, project titles, or PII).
    pub fn format_markdown(&self, signals: &SessionSignals, ctx: &FeedbackContext) -> String {
        let mut out = String::new();
        out.push_str("## Nyx Feedback\n\n");
        let mood_str = self.mood.map(Mood::label).unwrap_or("Unspecified");
        let _ = writeln!(out, "- **Pulse:** {mood_str}");
        if !self.areas.is_empty() {
            let names: Vec<&str> = self.areas.iter().map(|a| a.label()).collect();
            let _ = writeln!(out, "- **Areas:** {}", names.join(", "));
        }
        if !self.quick_note.trim().is_empty() {
            let _ = write!(out, "\n### Quick note\n{}\n", self.quick_note.trim());
        }
        if !self.trying_to_do.trim().is_empty() {
            let _ = write!(
                out,
                "\n### What I was trying to accomplish\n{}\n",
                self.trying_to_do.trim()
            );
        }
        if !self.hesitation.trim().is_empty() {
            let _ = write!(
                out,
                "\n### Where I hesitated, retried, or expected something else\n{}\n",
                self.hesitation.trim()
            );
        }
        if self.include_app_os {
            out.push_str("\n### App & OS info\n");
            let _ = writeln!(out, "- **Version:** nyx v{}", ctx.app_version);
            let _ = writeln!(
                out,
                "- **Platform:** {}/{} ({})",
                ctx.os, ctx.arch, ctx.compute_feature
            );
            let _ = writeln!(
                out,
                "- **Display:** theme={}, contrast={}, scale={}",
                ctx.theme, ctx.contrast, ctx.scale
            );
        }
        if self.include_signals {
            out.push_str("\n### Anonymous session friction summary\n");
            let _ = writeln!(
                out,
                "- **Active view:** page={}, tab={}",
                ctx.active_page, ctx.active_tab
            );
            let _ = writeln!(
                out,
                "- **Activity:** tab_switches={}, undo={}, cancelled_jobs={}, slow_frames(>33ms)={}",
                signals.tab_switches, signals.undo_count, signals.cancelled_jobs, signals.slow_frames
            );
            let _ = writeln!(
                out,
                "- **Error counts:** mesh={}, solve={}, script_check={}, script_run={}, validation={}",
                signals.mesh_errors,
                signals.solve_errors,
                signals.script_check_errors,
                signals.script_run_errors,
                signals.validation_errors
            );
            if !signals.recent_error_kinds.is_empty() {
                let kinds: Vec<&str> = signals.recent_error_kinds.iter().copied().collect();
                let _ = writeln!(out, "- **Recent error kinds:** {}", kinds.join(", "));
            }
        }
        if self.include_physics {
            out.push_str("\n### Active physics & study kind\n");
            let phys = ctx.physics_kind.as_deref().unwrap_or("none");
            let study = ctx.study_kind.as_deref().unwrap_or("none");
            let dim = ctx.dim_label.unwrap_or("unknown");
            let _ = writeln!(out, "- **Model kind:** {phys} / {study} / {dim}");
        }
        out
    }

    /// Builds `https://nyxart.org/feedback/#<percent-encoded-compact-params>`.
    ///
    /// Uses the URL `#fragment` exclusively so parameters remain client-side and are never logged by HTTP servers.
    /// Keys match the website `/feedback/` fragment hydrator (`mood`, `area`, `note`, `goal`, `friction`, `ctx`).
    pub fn yakforms_url(&self, signals: &SessionSignals, ctx: &FeedbackContext) -> String {
        let mut params: Vec<String> = Vec::new();
        if let Some(m) = self.mood {
            params.push(format!("mood={}", percent_encode(m.slug())));
        }
        if !self.areas.is_empty() {
            let joined = self
                .areas
                .iter()
                .map(|a| a.label())
                .collect::<Vec<_>>()
                .join(",");
            params.push(format!("area={}", percent_encode(&joined)));
        }
        let note_trim = self.quick_note.trim();
        if !note_trim.is_empty() {
            let short_note: String = note_trim.chars().take(280).collect();
            params.push(format!("note={}", percent_encode(&short_note)));
        }
        let goal_trim = self.trying_to_do.trim();
        if !goal_trim.is_empty() {
            let short_goal: String = goal_trim.chars().take(240).collect();
            params.push(format!("goal={}", percent_encode(&short_goal)));
        }
        let friction_trim = self.hesitation.trim();
        if !friction_trim.is_empty() {
            let short_friction: String = friction_trim.chars().take(240).collect();
            params.push(format!("friction={}", percent_encode(&short_friction)));
        }
        let mut ctx_parts: Vec<String> = Vec::new();
        if self.include_app_os {
            ctx_parts.push(format!(
                "nyx v{} ({}/{}, {}, theme={}, contrast={}, scale={})",
                ctx.app_version,
                ctx.os,
                ctx.arch,
                ctx.compute_feature,
                ctx.theme,
                ctx.contrast,
                ctx.scale
            ));
        }
        if self.include_signals {
            let mut sig = format!(
                "view={}/{}; switches={}, undo={}, cancels={}, slow={}; err(mesh={}, solve={}, chk={}, run={}, val={})",
                ctx.active_page,
                ctx.active_tab,
                signals.tab_switches,
                signals.undo_count,
                signals.cancelled_jobs,
                signals.slow_frames,
                signals.mesh_errors,
                signals.solve_errors,
                signals.script_check_errors,
                signals.script_run_errors,
                signals.validation_errors
            );
            if !signals.recent_error_kinds.is_empty() {
                let kinds: Vec<&str> = signals.recent_error_kinds.iter().copied().collect();
                let _ = write!(sig, "; recent=[{}]", kinds.join(","));
            }
            ctx_parts.push(sig);
        }
        if self.include_physics {
            let phys = ctx.physics_kind.as_deref().unwrap_or("none");
            let study = ctx.study_kind.as_deref().unwrap_or("none");
            let dim = ctx.dim_label.unwrap_or("unknown");
            ctx_parts.push(format!("model={phys}/{study}/{dim}"));
        }
        if !ctx_parts.is_empty() {
            params.push(format!("ctx={}", percent_encode(&ctx_parts.join(" | "))));
        }
        let mut url = format!("{YAKFORMS_FEEDBACK_URL}#");
        const MAX_YAKFORMS_URL: usize = 2000;
        for (i, part) in params.iter().enumerate() {
            let sep = if i == 0 { "" } else { "&" };
            if url.len() + sep.len() + part.len() > MAX_YAKFORMS_URL {
                break;
            }
            url.push_str(sep);
            url.push_str(part);
        }
        url
    }

    /// Builds a pre-filled GitHub issue URL safely truncated to `<= MAX_GITHUB_ISSUE_URL_LEN` (3500) chars.
    pub fn github_issue_url(&self, signals: &SessionSignals, ctx: &FeedbackContext) -> String {
        let mood_word = self.mood.map(Mood::label).unwrap_or("Session");
        let snippet: String = self
            .quick_note
            .trim()
            .lines()
            .next()
            .unwrap_or("")
            .chars()
            .take(60)
            .collect();
        let raw_title = if snippet.is_empty() {
            format!("Feedback ({mood_word}) — nyx v{}", ctx.app_version)
        } else {
            format!("Feedback ({mood_word}): {snippet}")
        };
        let encoded_title = percent_encode(&raw_title);
        let prefix = format!(
            "{GITHUB_ISSUE_BASE_URL}?template=feedback.yml&labels=feedback&title={encoded_title}&body="
        );
        let body = self.format_markdown(signals, ctx);
        let remaining = MAX_GITHUB_ISSUE_URL_LEN.saturating_sub(prefix.len());
        let encoded_full = percent_encode(&body);
        if encoded_full.len() <= remaining {
            return format!("{prefix}{encoded_full}");
        }
        const TRUNC_NOTE: &str =
            "\n\n_(truncated to fit URL limit; use Copy Markdown for full text)_";
        let encoded_note = percent_encode(TRUNC_NOTE);
        let budget = remaining.saturating_sub(encoded_note.len());
        let mut encoded_body = String::with_capacity(remaining);
        for ch in body.chars() {
            let mut buf = [0u8; 4];
            let piece = percent_encode(ch.encode_utf8(&mut buf));
            if encoded_body.len() + piece.len() > budget {
                break;
            }
            encoded_body.push_str(&piece);
        }
        if encoded_body.len() + encoded_note.len() <= remaining {
            encoded_body.push_str(&encoded_note);
        }
        format!("{prefix}{encoded_body}")
    }
}

/// RFC 3986 percent-encoding for UTF-8 strings (zero external crates).
pub fn percent_encode(input: &str) -> String {
    const HEX: &[u8; 16] = b"0123456789ABCDEF";
    let mut out = String::with_capacity(input.len());
    for &b in input.as_bytes() {
        let unreserved = b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~');
        if unreserved {
            out.push(b as char);
        } else {
            out.push('%');
            out.push(HEX[(b >> 4) as usize] as char);
            out.push(HEX[(b & 0x0f) as usize] as char);
        }
    }
    out
}

impl App {
    /// Captures the current coarse, privacy-minimal context snapshot for the Feedback sheet.
    pub fn feedback_context(&self, ctx: &egui::Context) -> FeedbackContext {
        let settings = self.shell.settings();
        let look = theme::look(ctx);
        let theme_desc = if settings.theme == "system" {
            if look.dark {
                "system (dark)".into()
            } else {
                "system (light)".into()
            }
        } else {
            settings.theme.clone()
        };
        let contrast_desc = if look.high_contrast {
            "high".into()
        } else {
            settings.contrast.clone()
        };
        let scale_desc = format!(
            "{} ({:.0}%)",
            settings.scale_mode,
            ctx.zoom_factor() * 100.0
        );
        let active_page = if !self.shell.active() {
            "Classic"
        } else {
            match self.shell.page {
                Page::Dashboard => "Dashboard",
                Page::Workflow(_) => "Workflow",
                Page::Settings => "Settings",
            }
        };
        let tab_now = match &self.shell.page {
            Page::Workflow(id) => self.shell.open.get(id).map(|w| w.tab).unwrap_or(self.tab),
            _ if !self.shell.active() => self.tab,
            _ => self.tab,
        };
        let active_tab = if self.shell.active() && !matches!(self.shell.page, Page::Workflow(_)) {
            "None"
        } else {
            match tab_now {
                Tab::Geometry => "Geometry",
                Tab::Materials => "Materials",
                Tab::Physics => "Conditions",
                Tab::Study => "Study",
                Tab::Results => "Results",
                Tab::Analysis => "Analysis",
            }
        };
        let physics_kind = self.active();
        let study_kind = physics_kind
            .as_deref()
            .and_then(|id| self.engine.project().spec(id))
            .map(|s| s.study.kind.clone())
            .filter(|k| !k.is_empty());
        let dim_label = match self.engine.project().geometry.dim {
            2 => Some("2D"),
            3 => Some("3D"),
            _ => None,
        };
        FeedbackContext {
            app_version: env!("CARGO_PKG_VERSION").to_string(),
            os: std::env::consts::OS,
            arch: std::env::consts::ARCH,
            compute_feature: if cfg!(feature = "gpu") { "gpu" } else { "cpu" },
            theme: theme_desc,
            contrast: contrast_desc,
            scale: scale_desc,
            active_page,
            active_tab,
            physics_kind,
            study_kind,
            dim_label,
        }
    }

    /// Renders the two-tier privacy-minimal Feedback modal (`Sheet::Feedback`).
    pub fn sheet_feedback(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        ui.label(kit::title("Send feedback", 30.0));
        ui.label(
            kit::muted(
                ui,
                "Nothing is sent automatically or written to disk. Review the exact text below before you share it.",
            )
            .size(12.5),
        );
        ui.add_space(10.0);

        // Tier 1: Quick pulse (5-15 seconds)
        kit::label_caps(ui, "Quick pulse", "How did this session feel?");
        ui.add_space(4.0);
        ui.horizontal_wrapped(|ui| {
            for mood in Mood::ALL {
                let on = self.user_feedback.mood == Some(mood);
                if kit::pill(ui, on, mood.label()).clicked() {
                    self.user_feedback.mood = if on { None } else { Some(mood) };
                    self.user_feedback.status_msg = None;
                }
            }
        });
        ui.add_space(6.0);
        ui.add(
            egui::TextEdit::multiline(&mut self.user_feedback.quick_note)
                .desired_rows(2)
                .desired_width(f32::INFINITY)
                .hint_text("Quick note (optional) — what stood out or tripped you up?"),
        );

        ui.add_space(8.0);

        // Tier 2: Detailed feedback (collapsible)
        egui::CollapsingHeader::new("Add more detail (optional)")
            .default_open(false)
            .show(ui, |ui| {
                ui.add_space(4.0);
                ui.label(kit::muted(ui, "Areas (select any that apply):").size(12.5));
                ui.horizontal_wrapped(|ui| {
                    for area in FeedbackArea::ALL {
                        let on = self.user_feedback.areas.contains(&area);
                        if kit::pill(ui, on, area.label()).clicked() {
                            self.user_feedback.toggle_area(area);
                            self.user_feedback.status_msg = None;
                        }
                    }
                });
                ui.add_space(6.0);
                ui.label(RichText::new("What were you trying to accomplish?").size(12.5));
                ui.add(
                    egui::TextEdit::multiline(&mut self.user_feedback.trying_to_do)
                        .desired_rows(2)
                        .desired_width(f32::INFINITY)
                        .hint_text("e.g. Find TE modes of a silicon waveguide and sweep width"),
                );
                ui.add_space(6.0);
                ui.label(
                    RichText::new("Where did you hesitate, retry, or expect something else?")
                        .size(12.5),
                );
                ui.add(
                    egui::TextEdit::multiline(&mut self.user_feedback.hesitation)
                        .desired_rows(2)
                        .desired_width(f32::INFINITY)
                        .hint_text("e.g. Hard to tell which boundary label matched the PML"),
                );
            });

        ui.add_space(10.0);

        // Opt-in, fully previewable Context Snapshot
        let fb_ctx = self.feedback_context(&ctx);
        kit::plain_card(ui, |ui| {
            ui.set_width(ui.available_width());
            kit::label_caps(ui, "Context snapshot", "Opt-in — previewed live below");
            ui.add_space(4.0);
            ui.checkbox(
                &mut self.user_feedback.include_app_os,
                format!(
                    "App & OS info (nyx v{}, {}/{}, {}, theme {}, scale {})",
                    fb_ctx.app_version,
                    fb_ctx.os,
                    fb_ctx.arch,
                    fb_ctx.compute_feature,
                    fb_ctx.theme,
                    fb_ctx.scale
                ),
            );
            ui.checkbox(
                &mut self.user_feedback.include_signals,
                "Anonymous session friction summary (in-RAM counts + active page/tab only; zero paths or PII)",
            );
            let phys_preview = format!(
                "{} / {} / {}",
                fb_ctx.physics_kind.as_deref().unwrap_or("none"),
                fb_ctx.study_kind.as_deref().unwrap_or("none"),
                fb_ctx.dim_label.unwrap_or("unknown"),
            );
            ui.checkbox(
                &mut self.user_feedback.include_physics,
                format!("Active physics & study kind ({phys_preview})"),
            );

            ui.add_space(6.0);
            let markdown = self
                .user_feedback
                .format_markdown(&self.session_signals, &fb_ctx);
            egui::Frame::new()
                .fill(theme::page(&ctx))
                .stroke(egui::Stroke::new(1.0, theme::line(&ctx)))
                .corner_radius(egui::CornerRadius::same(8))
                .inner_margin(egui::Margin::same(8))
                .show(ui, |ui| {
                    ui.set_width(ui.available_width());
                    egui::ScrollArea::vertical()
                        .id_salt("feedback_markdown_preview")
                        .max_height(110.0)
                        .auto_shrink([false, true])
                        .show(ui, |ui| {
                            ui.add(egui::Label::new(kit::mono(&markdown).size(11.5)).wrap());
                        });
                });
        });

        ui.add_space(10.0);

        // Actions
        let markdown = self
            .user_feedback
            .format_markdown(&self.session_signals, &fb_ctx);
        ui.horizontal_wrapped(|ui| {
            if kit::primary(ui, "Open Feedback Form (Yakforms / Web)")
                .on_hover_text("Copies the full markdown to your clipboard and opens nyxart.org/feedback/ with client-side #fragment prefill")
                .clicked()
            {
                let url = self.user_feedback.yakforms_url(&self.session_signals, &fb_ctx);
                ctx.copy_text(markdown.clone());
                ctx.open_url(egui::OpenUrl::new_tab(url));
                self.user_feedback.status_msg = Some("Copied to clipboard & opened nyxart.org/feedback/".into());
            }
            if kit::ghost(ui, "Open GitHub Issue")
                .on_hover_text("Opens a pre-filled GitHub feedback issue in your browser")
                .clicked()
            {
                let url = self.user_feedback.github_issue_url(&self.session_signals, &fb_ctx);
                ctx.open_url(egui::OpenUrl::new_tab(url));
                self.user_feedback.status_msg = Some("Opened pre-filled GitHub issue form.".into());
            }
            if kit::ghost(ui, "Copy Markdown").clicked() {
                ctx.copy_text(markdown.clone());
                self.user_feedback.status_msg = Some("Copied feedback markdown to clipboard.".into());
            }
            if kit::ghost(ui, "Save .md...").clicked() {
                if let Some(path) = rfd::FileDialog::new()
                    .add_filter("Markdown", &["md"])
                    .set_file_name("nyx-feedback.md")
                    .save_file()
                {
                    match std::fs::write(&path, &markdown) {
                        Ok(()) => {
                            self.user_feedback.status_msg = Some(format!("Saved feedback to {}", path.display()));
                        }
                        Err(e) => {
                            self.user_feedback.status_msg = Some(format!("Could not save feedback: {e}"));
                        }
                    }
                }
            }
        });
        if let Some(msg) = &self.user_feedback.status_msg {
            ui.add_space(6.0);
            ui.label(RichText::new(msg).color(theme::success(&ctx)).size(12.5));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_context() -> FeedbackContext {
        FeedbackContext {
            app_version: "0.3.0".into(),
            os: "windows",
            arch: "x86_64",
            compute_feature: "cpu",
            theme: "dark".into(),
            contrast: "standard".into(),
            scale: "auto (125%)".into(),
            active_page: "Workflow",
            active_tab: "Conditions",
            physics_kind: Some("ems".into()),
            study_kind: Some("modes".into()),
            dim_label: Some("2D"),
        }
    }

    #[test]
    fn session_signals_cap_recent_error_kinds_at_five_and_count_friction() {
        let mut s = SessionSignals::default();
        s.record_tab_switch();
        s.record_tab_switch();
        s.record_undo();
        s.record_cancel();
        s.record_slow_frame();
        s.record_mesh_error();
        s.record_solve_error();
        s.record_script_check_error();
        s.record_script_run_error();
        s.record_validation_error();
        s.record_mesh_error();

        assert_eq!(s.tab_switches, 2);
        assert_eq!(s.undo_count, 1);
        assert_eq!(s.cancelled_jobs, 1);
        assert_eq!(s.slow_frames, 1);
        assert_eq!(s.mesh_errors, 2);
        assert_eq!(s.solve_errors, 1);
        assert_eq!(s.script_check_errors, 1);
        assert_eq!(s.script_run_errors, 1);
        assert_eq!(s.validation_errors, 1);
        assert_eq!(s.recent_error_kinds.len(), 5);
        assert_eq!(
            s.recent_error_kinds.iter().copied().collect::<Vec<_>>(),
            vec![
                "solver",
                "script_check",
                "script_run",
                "validation",
                "mesh_build"
            ]
        );
    }

    #[test]
    fn markdown_formatting_respects_opt_in_flags_and_contains_no_paths_or_pii() {
        let mut s = SessionSignals::default();
        s.record_tab_switch();
        s.record_mesh_error();
        s.record_solve_error();

        let mut form = FeedbackForm {
            mood: Some(Mood::SmallFriction),
            quick_note: "Boundary picker felt slightly hidden.".into(),
            areas: vec![FeedbackArea::Meshing, FeedbackArea::PhysicsSolver],
            trying_to_do: "Set a PML on outer edges".into(),
            hesitation: "Looked under Geometry first".into(),
            ..Default::default()
        };
        let ctx = sample_context();
        let md = form.format_markdown(&s, &ctx);

        assert!(md.contains("Small friction"));
        assert!(md.contains("Meshing, Physics & Solver"));
        assert!(md.contains("nyx v0.3.0"));
        assert!(md.contains("tab_switches=1"));
        assert!(md.contains("mesh=1, solve=1"));
        assert!(md.contains("mesh_build, solver"));
        assert!(
            !md.contains("Active physics & study kind"),
            "physics snapshot is OFF by default"
        );
        assert!(!md.contains("C:\\") && !md.contains("/home/") && !md.contains("/Users/"));

        form.include_physics = true;
        form.include_signals = false;
        let md2 = form.format_markdown(&s, &ctx);
        assert!(md2.contains("ems / modes / 2D"));
        assert!(!md2.contains("Anonymous session friction summary"));
    }

    #[test]
    fn percent_encoding_and_url_builders_respect_fragment_and_length_cap() {
        assert_eq!(percent_encode("abc-_.~123"), "abc-_.~123");
        assert_eq!(percent_encode("a b&c=d#e"), "a%20b%26c%3Dd%23e");
        assert_eq!(percent_encode("µm"), "%C2%B5m");

        let s = SessionSignals::default();
        let ctx = sample_context();
        let form = FeedbackForm {
            mood: Some(Mood::Bug),
            quick_note: "x".repeat(6000),
            trying_to_do: "y".repeat(4000),
            hesitation: "z".repeat(4000),
            include_physics: true,
            ..Default::default()
        };

        let yak = form.yakforms_url(&s, &ctx);
        assert!(yak.starts_with("https://nyxart.org/feedback/#"));
        assert!(
            !yak.contains('?'),
            "Yakforms params must stay client-side in #fragment"
        );
        assert!(yak.len() <= 2000);

        let gh = form.github_issue_url(&s, &ctx);
        assert!(gh.starts_with(
            "https://github.com/p-j-r/nyx/issues/new?template=feedback.yml&labels=feedback&title="
        ));
        assert!(
            gh.len() <= MAX_GITHUB_ISSUE_URL_LEN,
            "GitHub URL length {} exceeded {}",
            gh.len(),
            MAX_GITHUB_ISSUE_URL_LEN
        );
        // Ensure truncation never left a broken percent-escape at the tail
        assert!(!gh.ends_with('%'));
        if gh.len() >= 2 {
            assert_ne!(&gh[gh.len() - 2..gh.len() - 1], "%");
        }
    }

    #[test]
    fn feedback_sheet_and_update_pill_render_cleanly_in_egui() {
        let ctx = egui::Context::default();
        let mut app = App::with_context(ctx.clone());
        let root = std::env::temp_dir().join(format!("nyx-fb-ui-test-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        app.attach_workspace(root.clone());

        app.updater.status = crate::update::UpdateStatus::Available(crate::update::ReleaseInfo {
            tag: "v9.9.9".into(),
            version: crate::update::SemVer::parse("9.9.9").unwrap(),
            html_url: crate::update::RELEASES_HTML_URL.into(),
            published_at: None,
        });
        assert!(app.updater.visible_pill().is_some());

        app.shell.sheet = crate::shell::Sheet::Feedback;
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| app.shell_ui(ui));
        out.textures_delta.clear();

        app.shell.sheet = crate::shell::Sheet::About;
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| app.shell_ui(ui));
        out.textures_delta.clear();

        app.shell.sheet = crate::shell::Sheet::None;
        app.shell.page = Page::Settings;
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| app.shell_ui(ui));
        out.textures_delta.clear();

        let _ = std::fs::remove_dir_all(&root);
    }
}
