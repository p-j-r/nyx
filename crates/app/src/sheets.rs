// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The sheets that open over the shell (new workflow, search palette, versions, share, open a received file) and the settings page.

use crate::app::App;
use crate::examples::{self, BlankDim, Example};
use crate::kit;
use crate::shell::{Page, Sheet, Start};
use crate::theme;
use eframe::egui::{self, Color32, RichText};
use nyx_engine::facade::physics::ParamDesc;
use nyx_engine::facade::store::archive::{ExportOptions, Limits};
use nyx_engine::facade::store::util::{ago, now_secs};
use nyx_engine::facade::store::versions::{Change, VersionKind};
use nyx_engine::facade::store::{ShareLevel, Status, WorkflowDir};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};

/// Per-workflow-tab `.nys` script editor state stored on `OpenWf`.
#[derive(Clone, Default)]
pub struct ScriptTabState {
    pub open: bool,
    pub code: String,
    pub path: Option<std::path::PathBuf>,
    pub check_msg: Option<Result<String, String>>,
    pub output: Option<Result<String, String>>,
    pub expanded: bool,
    pub error_lines: Vec<(usize, String)>,
    pub pending_fill: Option<String>,
}

/// State of the in-window `.nys` script editor and runner sheet.
#[derive(Default)]
pub struct ScriptSheet {
    pub open: bool,
    pub code: String,
    pub path: Option<std::path::PathBuf>,
    pub check_msg: Option<Result<String, String>>,
    pub output: Option<Result<String, String>>,
    pub running: bool,
    pub confirm_destructive: Option<Vec<String>>,
    pub confirmed_destructive: bool,
    pub expanded: bool,
    pub error_lines: Vec<(usize, String)>,
    pub pending_fill: Option<String>,
}

impl ScriptSheet {
    /// Snapshot the per-tab script fields so `OpenWf` can preserve them across tab switches.
    pub fn tab_state(&self) -> ScriptTabState {
        ScriptTabState {
            open: self.open,
            code: self.code.clone(),
            path: self.path.clone(),
            check_msg: self.check_msg.clone(),
            output: self.output.clone(),
            expanded: self.expanded,
            error_lines: self.error_lines.clone(),
            pending_fill: self.pending_fill.clone(),
        }
    }

    /// Restore per-tab script fields after switching back to a workflow tab.
    pub fn apply_tab_state(&mut self, s: ScriptTabState) {
        self.open = s.open;
        self.code = s.code;
        self.path = s.path;
        self.check_msg = s.check_msg;
        self.output = s.output;
        self.expanded = s.expanded;
        self.error_lines = s.error_lines;
        self.pending_fill = s.pending_fill;
        self.confirm_destructive = None;
        self.confirmed_destructive = false;
    }
}

/// Start-from cards: `(title, subtitle, example filename prefix or None when blank)`.
const TEMPLATES: [(&str, &str, Option<&str>); 7] = [
    (
        "Optical waveguide",
        "Strip or rib cross-section, modes and n_eff",
        Some("15_soi_wire"),
    ),
    (
        "Strip on sapphire",
        "Optical and acoustic modes of a silicon strip",
        Some("13_silicon_on_sapphire"),
    ),
    (
        "Rectangular cavity",
        "3D electromagnetic eigenmodes of a box",
        Some("14_box_cavity"),
    ),
    (
        "Vibrating structure",
        "Solid mechanics, eigenfrequencies",
        Some("08_sapphire_cantilever"),
    ),
    (
        "Heat transfer",
        "Stationary or transient temperature",
        Some("03_heated_plate"),
    ),
    (
        "Electrostatics",
        "Potentials, fields, capacitance",
        Some("01_capacitor"),
    ),
    (
        "Blank experiment",
        "Choose physics, dimension and geometry yourself",
        None,
    ),
];

/// Goal-oriented presets for the Blank experiment starting point: `(label, physics_id, study_kind)`.
const BLANK_PRESETS: [(&str, &str, &str); 6] = [
    ("EM waves", "ems", ""),
    ("Electrostatics", "dfs", "electrostatic"),
    ("Heat transfer", "dfs", "heat_stationary"),
    ("Magnetostatics", "dfs", "magnetostatic"),
    ("Electrical conduction", "dfs", "conduction"),
    ("Solid mechanics", "sms", ""),
];

#[derive(Clone, Debug)]
struct NewDialogExtra {
    blank_preset: usize,
    blank_dim: BlankDim,
    examples_q: String,
    examples_physics: String,
}

impl Default for NewDialogExtra {
    fn default() -> Self {
        Self {
            blank_preset: 0,
            blank_dim: BlankDim::TwoD,
            examples_q: String::new(),
            examples_physics: String::new(),
        }
    }
}

#[derive(Clone, PartialEq, Eq)]
struct ShareSizeKey {
    wf_id: String,
    version: u32,
    run_count: usize,
    only_current: bool,
    exp: String,
    exclude: Vec<String>,
    exports_len: usize,
}

#[derive(Clone)]
struct ShareSizeCache {
    key: ShareSizeKey,
    sizes: [(ShareLevel, u64); 3],
    computed_at: std::time::Instant,
}

fn template_example(prefix: &str) -> Option<Example> {
    examples::list()
        .into_iter()
        .find(|e| e.filename.starts_with(prefix))
}

fn blank_preset_for(physics: &str, study: &str) -> usize {
    BLANK_PRESETS
        .iter()
        .position(|(_, p, s)| *p == physics && (s.is_empty() || *s == study))
        .unwrap_or(0)
}

fn blank_dim_from_label(dim_label: &str) -> BlankDim {
    match dim_label {
        "3D solid" => BlankDim::ThreeDSolid,
        "3D swept" => BlankDim::ThreeDSwept,
        _ => BlankDim::TwoD,
    }
}

/// Returns `base` or `"{base} 2"`, `"{base} 3"`, ... so default workflow titles stay unique among active workflows.
fn unique_workflow_title<'a>(base: &str, existing: impl IntoIterator<Item = &'a str>) -> String {
    let base = base.trim();
    let taken: BTreeSet<String> = existing
        .into_iter()
        .map(|s| s.trim().to_ascii_lowercase())
        .collect();
    if !taken.contains(&base.to_ascii_lowercase()) {
        return base.to_string();
    }
    let mut n = 2usize;
    loop {
        let cand = format!("{base} {n}");
        if !taken.contains(&cand.to_ascii_lowercase()) {
            return cand;
        }
        n += 1;
    }
}

impl App {
    pub fn sheets_ui(&mut self, ctx: &egui::Context) {
        if self.shell.page != Page::Settings {
            ctx.data_mut(|d| {
                d.insert_temp(
                    egui::Id::unique("nyx_last_non_settings_page"),
                    self.shell.page.clone(),
                )
            });
        }
        // in the window of the shell the script is a dock (`script_dock`, ADR 124); the plain window of the tests keeps the sheet
        if self.nys.open && !self.shell.active() {
            let had_confirm = self.nys.confirm_destructive.is_some();
            let modal_w = if self.nys.expanded { 1140.0 } else { 920.0 };
            if kit::modal(ctx, "nys_script", modal_w, |ui| self.sheet_script(ui)) && !had_confirm {
                self.nys.open = false;
            }
            self.nys_confirm_dialog(ctx);
            return;
        }
        let close = match self.shell.sheet {
            Sheet::None => return,
            Sheet::New => kit::modal(ctx, "new", 960.0, |ui| self.sheet_new(ui)),
            Sheet::Palette => kit::modal(ctx, "palette", 860.0, |ui| self.sheet_palette(ui)),
            Sheet::Versions => kit::modal(ctx, "versions", 1000.0, |ui| self.sheet_versions(ui)),
            Sheet::Share => kit::modal(ctx, "share", 820.0, |ui| self.sheet_share(ui)),
            Sheet::Open => kit::modal(ctx, "open", 820.0, |ui| self.sheet_open(ui)),
            Sheet::About => kit::modal(ctx, "about", 760.0, |ui| self.sheet_about(ui)),
            Sheet::Feedback => kit::modal(ctx, "feedback", 740.0, |ui| self.sheet_feedback(ui)),
        };
        if close {
            self.shell.sheet = Sheet::None;
        }
    }

    /// The script as a dock on the right of the window (ADR 124): the model stays in view, the editor takes the height, the check and the output sit under it.
    pub fn script_dock(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let avail = ui.available_width().max(640.0);
        let (panel_id, default_w, min_w, max_w) = if self.nys.expanded {
            let w = (avail * 0.74).clamp(640.0, (avail - 80.0).max(640.0));
            ("nys_dock_full", w, 520.0, (avail - 40.0).max(640.0))
        } else {
            let w = (avail * 0.42).clamp(480.0, 720.0);
            ("nys_dock", w, 340.0, (avail * 0.80).max(760.0))
        };
        egui::Panel::right(panel_id)
            .default_size(default_w)
            .size_range(min_w..=max_w)
            .resizable(true)
            .frame(
                egui::Frame::new()
                    .fill(theme::card(&ctx))
                    .inner_margin(egui::Margin::same(12))
                    .stroke(egui::Stroke::new(1.0, theme::line(&ctx))),
            )
            .show(ui, |ui| self.sheet_script(ui));
    }

    fn sync_nys_error_lines(&mut self, ctx: &egui::Context) {
        let fp = (self.nys.check_msg.clone(), self.nys.output.clone());
        let fp_id = egui::Id::unique("nyx_nys_diag_fp");
        let prev = ctx.data(|d| {
            d.get_temp::<(
                Option<Result<String, String>>,
                Option<Result<String, String>>,
            )>(fp_id)
        });
        if prev.as_ref() != Some(&fp) {
            self.nys.error_lines = parse_error_lines(&self.nys.check_msg, &self.nys.output);
            ctx.data_mut(|d| d.insert_temp(fp_id, fp));
        }
    }

    pub fn sheet_script(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        self.sync_nys_error_lines(&ctx);
        let editor_id = ui.make_persistent_id("nys_code_editor");
        crate::commands::record_landmark_focus(
            &ctx,
            crate::commands::Landmark::ScriptDock,
            editor_id,
        );
        if self.shell.sheet == Sheet::None
            && self.nys.confirm_destructive.is_none()
            && !self.shell.confirm_cancel
        {
            let editor_focused = ctx.memory(|m| m.has_focus(editor_id));
            let can_run = !self.nys.running && self.busy.is_none();
            let can_esc = self.busy.is_none()
                && !crate::commands::has_active_callout(&ctx)
                && !crate::commands::is_vernier_open(&ctx)
                && !crate::kit::has_open_row_tray(&ctx);
            let (cmd_shift_enter, cmd_enter, esc) = ctx.input_mut(|i| {
                (
                    i.consume_key(
                        egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
                        egui::Key::Enter,
                    ),
                    if can_run {
                        i.consume_key(egui::Modifiers::COMMAND, egui::Key::Enter)
                    } else {
                        false
                    },
                    if can_esc {
                        i.consume_key(egui::Modifiers::NONE, egui::Key::Escape)
                    } else {
                        false
                    },
                )
            });
            if cmd_shift_enter {
                self.check_nys_script();
            } else if cmd_enter {
                self.request_run_nys_script();
            }
            if esc {
                if self.nys.pending_fill.is_some() {
                    self.nys.pending_fill = None;
                } else if editor_focused {
                    ctx.memory_mut(|m| m.surrender_focus(editor_id));
                } else {
                    self.nys.open = false;
                }
            }
        }
        let mut close_dock = false;
        let mut toggle_expanded = false;
        let pal = theme::section_palette(&ctx, theme::SectionTone::Physics);
        let hdr = egui::Frame::new()
            .fill(pal.header_bg)
            .stroke(egui::Stroke::new(1.0, pal.outline))
            .corner_radius(egui::CornerRadius::same(10))
            .inner_margin(egui::Margin {
                left: 12,
                right: 8,
                top: 6,
                bottom: 6,
            })
            .show(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new("Script")
                            .strong()
                            .size(14.0)
                            .color(pal.title_fg),
                    );
                    ui.label(
                        RichText::new(".nys")
                            .monospace()
                            .size(12.5)
                            .color(pal.badge_fg),
                    );
                    kit::badge(ui, pal.badge_bg, pal.badge_fg, "Live Model Truth");
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui
                            .small_button("✕")
                            .on_hover_text("Close the script (Esc or Ctrl+Shift+R)")
                            .clicked()
                        {
                            close_dock = true;
                        }
                        let toggle_label = if self.nys.expanded {
                            "Dock"
                        } else {
                            "Full view"
                        };
                        if ui
                            .small_button(toggle_label)
                            .on_hover_text("Toggle between docked and expanded script editor")
                            .clicked()
                        {
                            toggle_expanded = true;
                        }
                        ui.label(kit::muted(ui, "Ctrl+Shift+R · Esc").size(11.0));
                    });
                });
            });
        let hr = hdr.response.rect;
        ui.painter().rect_filled(
            egui::Rect::from_min_max(hr.min, egui::pos2(hr.left() + 3.5, hr.bottom())),
            egui::CornerRadius {
                nw: 9,
                sw: 9,
                ne: 0,
                se: 0,
            },
            pal.bar,
        );
        if close_dock {
            self.nys.open = false;
        }
        if toggle_expanded {
            self.nys.expanded = !self.nys.expanded;
        }
        ui.add_space(4.0);
        ui.label(kit::muted(ui, "Python syntax, run on the open setup by nyx-script-worker. What it changes shows in the model at once.").size(12.0));
        ui.add_space(6.0);
        ui.horizontal_wrapped(|ui| {
            let can_run = !self.nys.running && self.busy.is_none();
            if kit::primary_enabled(ui, can_run, if self.nys.running { "Running..." } else { "Run script   Ctrl+Enter" }).on_hover_text("Run the script on the open setup (Ctrl+Enter)").clicked() {
                self.request_run_nys_script();
            }
            if kit::ghost(ui, "Check   Ctrl+Shift+Enter").on_hover_text("Parse and validate every nyx command and argument without running (Ctrl+Shift+Enter)").clicked() {
                self.check_nys_script();
            }
            if kit::ghost(ui, "Fill from model").on_hover_text("Compare or replace the editor contents with the .nys commands that build the current model").clicked() {
                if self.nys.code.trim().is_empty() {
                    self.fill_nys_from_model();
                } else {
                    let _ = self.push_edits();
                    if let Ok(v) = self.engine.call("project_script", &serde_json::json!({})) {
                        if let Some(s) = v["script"].as_str() {
                            if s == self.nys.code {
                                self.nys.pending_fill = None;
                                self.status = "Script editor already matches the current model.".into();
                            } else {
                                self.nys.pending_fill = Some(s.to_string());
                            }
                        }
                    }
                }
            }
            ui.menu_button("File ▾", |ui| {
                if ui.button("Load .nys...").clicked() {
                    self.load_nys_file();
                    ui.close();
                }
                if ui.button("Save .nys...").clicked() {
                    self.save_nys_file();
                    ui.close();
                }
            });
        });
        if let Some(p) = &self.nys.path {
            ui.label(kit::mono(p.display().to_string()).size(12.0));
        }
        if let Some(pending) = self.nys.pending_fill.clone() {
            ui.add_space(6.0);
            let mut replace = false;
            let mut cancel = false;
            kit::shaded_section(
                ui,
                theme::SectionTone::Physics,
                "Model Sync Diff",
                Some("- editor / + model"),
                |ui| {
                    ui.horizontal_wrapped(|ui| {
                        if ui.button("Cancel").clicked() {
                            cancel = true;
                        }
                        if kit::primary(ui, "Replace editor with model").clicked() {
                            replace = true;
                        }
                    });
                    ui.add_space(4.0);
                    let diff = lcs_line_diff(&self.nys.code, &pending);
                    let add_bg = theme::with_alpha(theme::success(&ctx), 28);
                    let del_bg = theme::with_alpha(theme::danger(&ctx), 28);
                    egui::ScrollArea::both()
                        .id_salt("nys_diff_scroll")
                        .max_height(180.0)
                        .auto_shrink([false, true])
                        .show(ui, |ui| {
                            for d in &diff {
                                let (prefix, text, col, bg) = match d {
                                    DiffLine::Same(l) => {
                                        ("  ", l.as_str(), theme::muted(&ctx), Color32::TRANSPARENT)
                                    }
                                    DiffLine::Del(l) => {
                                        ("- ", l.as_str(), theme::danger(&ctx), del_bg)
                                    }
                                    DiffLine::Add(l) => {
                                        ("+ ", l.as_str(), theme::success(&ctx), add_bg)
                                    }
                                };
                                let line_str = format!("{prefix}{text}");
                                let resp = egui::Frame::new()
                                    .fill(bg)
                                    .inner_margin(egui::Margin::symmetric(4, 1))
                                    .show(ui, |ui| {
                                        ui.set_min_width(ui.available_width());
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(line_str)
                                                    .monospace()
                                                    .size(12.0)
                                                    .color(col),
                                            )
                                            .extend(),
                                        );
                                    });
                                let _ = resp;
                            }
                        });
                },
            );
            if replace {
                self.nys.code = pending;
                self.nys.pending_fill = None;
                self.nys.check_msg = None;
                self.nys.error_lines.clear();
            } else if cancel {
                self.nys.pending_fill = None;
            }
        }
        ui.add_space(4.0);
        // Reserve space for messages and the collapsed automation notes below the editor
        let has_msgs =
            self.nys.running || self.nys.check_msg.is_some() || self.nys.output.is_some();
        let footer_reserve = 32.0;
        let avail_h = (ui.available_height() - footer_reserve).max(160.0);
        let editor_h = if has_msgs {
            (avail_h * 0.56).max(150.0)
        } else {
            (avail_h - 6.0).max(160.0)
        };
        let mono_font = egui::TextStyle::Monospace.resolve(ui.style());
        let row_h = ui.fonts_mut(|f| f.row_height(&mono_font)).max(12.0);
        let char_w = ui.fonts_mut(|f| f.glyph_width(&mono_font, '0')).max(6.0);
        let line_count = self.nys.code.split('\n').count().max(1);
        let digits = line_count.to_string().len().max(2);
        let gutter_w = digits as f32 * char_w + 26.0;
        let check_error_set: BTreeSet<usize> =
            self.nys.error_lines.iter().map(|(ln, _)| *ln).collect();
        let nys_commands = std::sync::Arc::clone(&self.nys_commands);

        let mut layouter = |ui: &egui::Ui, buf: &dyn egui::TextBuffer, _wrap_width: f32| {
            let job = nys_highlight_layout(
                ui.ctx(),
                buf.as_str(),
                mono_font.clone(),
                &check_error_set,
                Some(nys_commands.as_ref()),
            );
            ui.fonts_mut(|f| f.layout_job(job))
        };

        egui::Frame::new()
            .fill(theme::card(&ctx))
            .stroke(egui::Stroke::new(1.0, theme::edge(&ctx)))
            .corner_radius(8)
            .show(ui, |ui| {
                egui::ScrollArea::both()
                    .id_salt("nys_code_scroll")
                    .max_height(editor_h)
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        ui.horizontal_top(|ui| {
                            ui.spacing_mut().item_spacing.x = 0.0;
                            let est_h = (line_count as f32 * row_h + 10.0).max(editor_h - 2.0);
                            let (gutter_alloc, _) = ui.allocate_exact_size(egui::vec2(gutter_w, est_h), egui::Sense::hover());
                            let out = egui::TextEdit::multiline(&mut self.nys.code)
                                .id(editor_id)
                                .code_editor()
                                .frame(egui::Frame::NONE)
                                .margin(egui::Margin::symmetric(8, 4))
                                .desired_rows((editor_h / row_h).floor().max(6.0) as usize)
                                .desired_width(f32::INFINITY)
                                .lock_focus(true)
                                .layouter(&mut layouter)
                                .hint_text("# Write .nys commands here, e.g.\n# nyx.mesh_build()\n# nyx.solve_run()")
                                .show(ui);

                            // Merge live parse diagnostics with check/run errors (check/run errors take priority on the same line).
                            let live_parsed = cached_highlight_parse(&ctx, &self.nys.code, Some(self.nys_commands.as_ref()));
                            let error_map = merge_error_lines(&self.nys.code, &self.nys.error_lines, &live_parsed.diagnostics);

                            // Paint gutter aligned 1:1 with the laid-out rows of the TextEdit galley
                            let full_gutter = egui::Rect::from_min_max(
                                gutter_alloc.min,
                                egui::pos2(gutter_alloc.max.x, gutter_alloc.max.y.max(out.response.rect.bottom())),
                            );
                            let p = ui.painter();
                            p.rect_filled(full_gutter, 0.0, theme::page(&ctx));
                            p.line_segment(
                                [egui::pos2(full_gutter.right(), full_gutter.top()), egui::pos2(full_gutter.right(), full_gutter.bottom())],
                                egui::Stroke::new(1.0, theme::line(&ctx)),
                            );

                            let rows = &out.galley.rows;
                            let mut logical_line = 1usize;
                            if rows.is_empty() {
                                let y = out.galley_pos.y;
                                p.text(
                                    egui::pos2(full_gutter.right() - 6.0, y + row_h * 0.5),
                                    egui::Align2::RIGHT_CENTER,
                                    "1",
                                    mono_font.clone(),
                                    theme::muted(&ctx),
                                );
                            } else {
                                for (idx, row) in rows.iter().enumerate() {
                                    let row_top = out.galley_pos.y + row.rect().top();
                                    let row_bot = out.galley_pos.y + row.rect().bottom();
                                    let row_mid_y = (row_top + row_bot) * 0.5;
                                    let is_line_start = idx == 0 || rows[idx - 1].ends_with_newline;
                                    if is_line_start {
                                        let err_msg = error_map.get(&logical_line);
                                        if let Some(msg) = err_msg {
                                            let g_row = egui::Rect::from_min_max(
                                                egui::pos2(full_gutter.left(), row_top),
                                                egui::pos2(full_gutter.right(), row_bot),
                                            );
                                            p.rect_filled(g_row, 0.0, theme::syntax_error_bg(&ctx));
                                            let c_row = egui::Rect::from_min_max(
                                                egui::pos2(out.response.rect.left(), row_top),
                                                egui::pos2(out.response.rect.right(), row_bot),
                                            );
                                            p.rect_filled(c_row, 0.0, theme::syntax_error_bg(&ctx));
                                            p.text(
                                                egui::pos2(full_gutter.left() + 5.0, row_mid_y),
                                                egui::Align2::LEFT_CENTER,
                                                "●",
                                                mono_font.clone(),
                                                theme::danger(&ctx),
                                            );
                                            ui.interact(g_row, ui.scope_id().with(("err_ln", logical_line)), egui::Sense::hover())
                                                .on_hover_text(msg);
                                        }
                                        let num_col = if err_msg.is_some() { theme::danger(&ctx) } else { theme::muted(&ctx) };
                                        p.text(
                                            egui::pos2(full_gutter.right() - 6.0, row_mid_y),
                                            egui::Align2::RIGHT_CENTER,
                                            logical_line.to_string(),
                                            mono_font.clone(),
                                            num_col,
                                        );
                                    }
                                    if row.ends_with_newline {
                                        logical_line += 1;
                                    }
                                }
                            }
                        });
                    });
            });
        self.script_messages(ui, &ctx);
        ui.add_space(4.0);
        egui::CollapsingHeader::new("Automation & MCP notes")
            .default_open(false)
            .show(ui, |ui| {
                ui.label(kit::muted(ui, "• `.nys` scripts use Python syntax in the sandboxed nyx-script-worker with `nyx.*` commands preloaded.").size(12.0));
                ui.label(kit::muted(ui, "• `params` dict: passes sweep or automation arguments (e.g. `w = params.get(\"w\", 500e-9)`).").size(12.0));
                ui.label(kit::muted(ui, "• `allow_destructive`: destructive calls (`nyx.project_new`, `remove_*`) prompt in the GUI and require `allow_destructive=true` in MCP `script_run`.").size(12.0));
                ui.label(kit::muted(ui, "• CLI automation: run `nyx run script.nys` (or `nyx check script.nys`) headlessly without opening the window.").size(12.0));
            });
    }

    /// Runs the `.nys` script unless it calls destructive commands (`nyx.project_new`, `remove_*`, etc.), in which case a confirmation modal is opened first.
    pub fn request_run_nys_script(&mut self) {
        if self.nys.running {
            return;
        }
        if let Some((what, _)) = &self.busy {
            self.status = format!(
                "Busy ({what}): wait for it to finish{}",
                if self.job.as_ref().is_some_and(|j| j.2) {
                    " or cancel it"
                } else {
                    ""
                }
            );
            return;
        }
        self.nys.confirmed_destructive = false;
        let cmds = nyx_script::kernel::destructive_commands(&self.nys.code);
        if !cmds.is_empty() {
            self.nys.confirm_destructive = Some(cmds);
            return;
        }
        self.run_nys_script_with(false);
    }

    /// Ensures the current workflow is persisted and names its current version `"Before script"` before a destructive script runs.
    pub fn snapshot_before_script(&mut self) {
        if let Some(wid) = self.shell.current_mut().map(|w| w.id.clone()) {
            let _ = self.push_edits();
            let _ = self.ensure_dir(&wid);
            self.flush();
            if let Some(d) = self.shell.open.get_mut(&wid).and_then(|w| w.dir.as_mut()) {
                let v = d.wf.version;
                let _ = d.name_version(v, "Before script");
            }
        }
    }

    /// Confirmation modal shown before running a `.nys` script that contains destructive commands.
    pub fn nys_confirm_dialog(&mut self, ctx: &egui::Context) {
        let Some(cmds) = self.nys.confirm_destructive.clone() else {
            return;
        };
        enum ConfirmAct {
            NewWorkflow,
            Replace,
            Cancel,
        }
        let mut action = None;
        let esc_closed = kit::modal(ctx, "nys_confirm", 520.0, |ui| {
            ui.label(
                RichText::new("Script replaces the open model")
                    .strong()
                    .size(18.0),
            );
            ui.add_space(4.0);
            let cmd_list = cmds
                .iter()
                .map(|c| format!("nyx.{c}"))
                .collect::<Vec<_>>()
                .join(", ");
            ui.label(kit::muted(ui, format!("This script calls {cmd_list}, which replaces or modifies the currently open model.")));
            ui.add_space(10.0);
            ui.horizontal_wrapped(|ui| {
                if self.shell.active() && kit::primary(ui, "Run in new workflow").clicked() {
                    action = Some(ConfirmAct::NewWorkflow);
                }
                if kit::danger(ui, "Replace current workflow").clicked() {
                    action = Some(ConfirmAct::Replace);
                }
                if ui.button("Cancel").clicked() {
                    action = Some(ConfirmAct::Cancel);
                }
            });
        });
        match action {
            Some(ConfirmAct::NewWorkflow) => {
                let code = self.nys.code.clone();
                let path = self.nys.path.clone();
                self.nys.confirm_destructive = None;
                self.nys.confirmed_destructive = true;
                self.new_draft(
                    "Scripted workflow",
                    Start::Blank {
                        physics: "ems".into(),
                        three_d: false,
                    },
                );
                self.nys.code = code;
                self.nys.path = path;
                self.nys.open = true;
                self.run_nys_script_with(true);
            }
            Some(ConfirmAct::Replace) => {
                self.nys.confirm_destructive = None;
                self.nys.confirmed_destructive = true;
                self.snapshot_before_script();
                self.run_nys_script_with(true);
            }
            Some(ConfirmAct::Cancel) => {
                self.nys.confirm_destructive = None;
                self.nys.confirmed_destructive = false;
            }
            None if esc_closed => {
                self.nys.confirm_destructive = None;
                self.nys.confirmed_destructive = false;
            }
            None => {}
        }
    }

    fn load_nys_file(&mut self) {
        if let Some(p) = rfd::FileDialog::new()
            .add_filter("nyx script", &["nys"])
            .pick_file()
        {
            match std::fs::read_to_string(&p) {
                Ok(text) => {
                    self.nys.code = text.trim_start_matches('\u{feff}').to_string();
                    self.nys.path = Some(p);
                    self.nys.check_msg = None;
                    self.nys.error_lines.clear();
                    self.nys.pending_fill = None;
                }
                Err(e) => self.set_error(format!("Could not read script: {e}")),
            }
        }
    }

    fn save_nys_file(&mut self) {
        let default_name = self
            .nys
            .path
            .as_ref()
            .and_then(|p| p.file_name())
            .and_then(|n| n.to_str())
            .unwrap_or("script.nys")
            .to_string();
        if let Some(p) = rfd::FileDialog::new()
            .add_filter("nyx script", &["nys"])
            .set_file_name(default_name)
            .save_file()
        {
            match std::fs::write(&p, &self.nys.code) {
                Ok(()) => {
                    self.status = format!("Saved {}", p.display());
                    self.nys.path = Some(p);
                }
                Err(e) => self.set_error(format!("Could not write script: {e}")),
            }
        }
    }

    fn script_messages(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        if self.nys.running {
            ui.add_space(6.0);
            kit::status(
                ui,
                kit::State::Running,
                "Running script in nyx-script-worker...",
            );
        }
        if let Some(chk) = &self.nys.check_msg {
            ui.add_space(6.0);
            match chk {
                Ok(msg) => kit::status(ui, kit::State::Done, msg.clone()),
                Err(err) => {
                    kit::card(ui, theme::raised(ctx), theme::danger(ctx), 10, |ui| {
                        ui.set_width(ui.available_width());
                        ui.colored_label(
                            theme::danger(ctx),
                            RichText::new("Static check failed").strong(),
                        );
                        ui.label(kit::mono(err.as_str()).size(12.0));
                    });
                }
            }
        }
        if let Some(out) = &self.nys.output {
            ui.add_space(6.0);
            match out {
                Ok(text) => {
                    kit::plain_card(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(
                            RichText::new("Script output")
                                .strong()
                                .color(theme::success(ctx)),
                        );
                        egui::ScrollArea::vertical()
                            .id_salt("nys_out_scroll")
                            .max_height(160.0)
                            .show(ui, |ui| {
                                ui.add(
                                    egui::TextEdit::multiline(&mut text.as_str())
                                        .font(egui::TextStyle::Monospace)
                                        .desired_width(f32::INFINITY),
                                );
                            });
                    });
                }
                Err(err) => {
                    kit::card(ui, theme::raised(ctx), theme::danger(ctx), 10, |ui| {
                        ui.set_width(ui.available_width());
                        ui.colored_label(
                            theme::danger(ctx),
                            RichText::new("Script run failed").strong(),
                        );
                        egui::ScrollArea::vertical()
                            .id_salt("nys_err_scroll")
                            .max_height(160.0)
                            .show(ui, |ui| {
                                ui.label(kit::mono(err.as_str()).size(12.0));
                            });
                    });
                }
            }
        }
    }

    // ------------------------------------------------------------------------------------------------------ new workflow

    fn active_workflow_titles(&self) -> Vec<String> {
        let mut titles: Vec<String> = self.shell.open.values().map(|w| w.title()).collect();
        for e in &self.shell.entries {
            if e.wf.status == Status::Active {
                titles.push(e.wf.title.clone());
            }
        }
        titles
    }

    fn default_new_title(&self, base: &str) -> String {
        let existing = self.active_workflow_titles();
        unique_workflow_title(base, existing.iter().map(String::as_str))
    }

    fn sheet_new(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let extra_id = egui::Id::unique("nyx_new_dialog_extra");
        let mut extra = ctx
            .data(|d| d.get_temp::<NewDialogExtra>(extra_id))
            .unwrap_or_default();
        let sel = self.shell.new.template.min(TEMPLATES.len() - 1);
        let blank_idx = TEMPLATES.len() - 1;
        let is_blank = sel == blank_idx;
        let default_base = if is_blank {
            BLANK_PRESETS
                .get(extra.blank_preset)
                .map(|(l, _, _)| *l)
                .unwrap_or("Blank experiment")
        } else {
            TEMPLATES[sel].0
        };
        let suggested_title = self.default_new_title(default_base);

        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                ui.label(kit::title("Start a workflow", 36.0));
                ui.label(kit::muted(ui, "Pick a starting point. You can add more experiments to it later, and nothing is saved until you change something."));
            });
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| {
                ui.add(
                    egui::TextEdit::singleline(&mut self.shell.new.title)
                        .hint_text(format!("Name (default: {suggested_title})"))
                        .desired_width(260.0),
                );
            });
        });
        ui.add_space(8.0);
        kit::label_caps(ui, "Start from", "");
        ui.add_space(4.0);
        let cols_per_row = if ui.available_width() >= 680.0 { 4 } else { 2 };
        let w = (ui.available_width() - (cols_per_row as f32 - 1.0) * 12.0) / cols_per_row as f32;
        for row in 0..TEMPLATES.len().div_ceil(cols_per_row) {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 12.0;
                for col in 0..cols_per_row {
                    let i = row * cols_per_row + col;
                    let Some(&(title, text, prefix)) = TEMPLATES.get(i) else {
                        break;
                    };
                    let on = sel == i;
                    let r = egui::Frame::new()
                        .fill(if on {
                            theme::tint(&ctx)
                        } else {
                            theme::card(&ctx)
                        })
                        .stroke(egui::Stroke::new(
                            if on { 2.0 } else { 1.0 },
                            if on {
                                theme::accent(&ctx)
                            } else {
                                theme::line(&ctx)
                            },
                        ))
                        .corner_radius(12)
                        .inner_margin(egui::Margin::same(12))
                        .show(ui, |ui| {
                            ui.vertical(|ui| {
                                ui.set_width((w - 26.0).max(120.0));
                                ui.set_min_height(86.0);
                                ui.label(RichText::new(title).strong());
                                ui.label(kit::muted(ui, text).size(12.5));
                            })
                        });
                    let resp = ui.interact(
                        r.response.rect,
                        ui.scope_id().with(("tpl", i)),
                        egui::Sense::click(),
                    );
                    if resp.clicked() {
                        self.shell.new.template = i;
                        if let Some(ex) = prefix.and_then(template_example) {
                            self.shell.new.physics = ex.physics.clone();
                            self.shell.new.three_d = ex.dim_label != "2D";
                            extra.blank_dim = blank_dim_from_label(&ex.dim_label);
                            extra.blank_preset = blank_preset_for(&ex.physics, &ex.study);
                        }
                    }
                }
            });
            ui.add_space(8.0);
        }
        ui.separator();
        if is_blank {
            ui.horizontal_wrapped(|ui| {
                ui.label("Physics");
                for (pi, (label, phys, _)) in BLANK_PRESETS.iter().enumerate() {
                    if kit::pill(ui, extra.blank_preset == pi, *label).clicked() {
                        extra.blank_preset = pi;
                        self.shell.new.physics = (*phys).to_string();
                    }
                }
            });
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.label("Dimension");
                for (dim, label) in [
                    (BlankDim::TwoD, "2D section"),
                    (BlankDim::ThreeDSwept, "3D extruded (swept)"),
                    (BlankDim::ThreeDSolid, "3D solid (CAD-style)"),
                ] {
                    if ui.selectable_label(extra.blank_dim == dim, label).clicked() {
                        extra.blank_dim = dim;
                        self.shell.new.three_d = dim != BlankDim::TwoD;
                    }
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if kit::primary(ui, "Create workflow").clicked() {
                        ctx.data_mut(|d| d.insert_temp(extra_id, extra.clone()));
                        self.create_from_template();
                        return;
                    }
                    if ui.button("Cancel").clicked() {
                        self.shell.sheet = Sheet::None;
                    }
                });
            });
        } else {
            ui.horizontal_wrapped(|ui| {
                ui.add_enabled_ui(false, |ui| {
                    ui.label("Physics");
                    let tpl_ex = TEMPLATES[sel].2.and_then(template_example);
                    let phys_label = tpl_ex
                        .as_ref()
                        .map(|ex| crate::fmt::physics_sub_label(&ex.physics, &ex.study).to_string())
                        .unwrap_or_else(|| self.physics_name(&self.shell.new.physics));
                    kit::readonly_chip(ui, &phys_label);
                    ui.label("Dimension");
                    let dim_text = match extra.blank_dim {
                        BlankDim::TwoD => "2D section",
                        BlankDim::ThreeDSwept => "3D extruded (swept)",
                        BlankDim::ThreeDSolid => "3D solid (CAD-style)",
                    };
                    kit::readonly_chip(ui, dim_text);
                });
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if kit::primary(ui, "Create workflow").clicked() {
                        ctx.data_mut(|d| d.insert_temp(extra_id, extra.clone()));
                        self.create_from_template();
                        return;
                    }
                    if ui.button("Cancel").clicked() {
                        self.shell.sheet = Sheet::None;
                    }
                });
            });
        }
        ui.separator();
        let all_examples = examples::list();
        ui.horizontal_wrapped(|ui| {
            ui.label(kit::muted(ui, "Or"));
            if ui.link("Open a .nyx someone shared").clicked() {
                self.shell.sheet = Sheet::None;
                self.pick_nyx_file();
            }
            if ui.link("Import a .nyx.json project").clicked() {
                self.shell.sheet = Sheet::None;
                self.pick_nyx_file();
            }
            if ui.link("Write/run a .nys script...").clicked() {
                let title = if self.shell.new.title.trim().is_empty() {
                    self.default_new_title("Scripted workflow")
                } else {
                    self.shell.new.title.trim().to_string()
                };
                self.new_draft(
                    &title,
                    Start::Blank {
                        physics: "ems".into(),
                        three_d: false,
                    },
                );
                self.open_nys_script();
            }
            if ui
                .link(format!("Browse all {} examples", all_examples.len()))
                .clicked()
            {
                self.shell.new.all_examples = !self.shell.new.all_examples;
            }
        });
        if self.shell.new.all_examples {
            ui.add_space(6.0);
            ui.horizontal_wrapped(|ui| {
                ui.add(
                    egui::TextEdit::singleline(&mut extra.examples_q)
                        .hint_text("Search examples by title, study, material...")
                        .desired_width(260.0),
                );
                if kit::pill(ui, extra.examples_physics.is_empty(), "All").clicked() {
                    extra.examples_physics.clear();
                }
                for label in [
                    "EM waves",
                    "Solid mechanics",
                    "Electrostatics",
                    "Heat transfer",
                    "Magnetostatics",
                    "Electrical conduction",
                ] {
                    let has_any = all_examples
                        .iter()
                        .any(|e| crate::fmt::physics_sub_label(&e.physics, &e.study) == label);
                    if has_any && kit::pill(ui, extra.examples_physics == label, label).clicked() {
                        extra.examples_physics = label.to_string();
                    }
                }
            });
            ui.add_space(6.0);
            let q_toks: Vec<String> = extra
                .examples_q
                .split_whitespace()
                .map(|s| s.to_lowercase())
                .collect();
            let filtered: Vec<&Example> = all_examples
                .iter()
                .filter(|e| {
                    let phys_lbl = crate::fmt::physics_sub_label(&e.physics, &e.study);
                    if !extra.examples_physics.is_empty() && phys_lbl != extra.examples_physics {
                        return false;
                    }
                    if q_toks.is_empty() {
                        return true;
                    }
                    let study_lbl = crate::fmt::human_study_name(&e.physics, &e.study);
                    let hay = format!(
                        "{} {} {} {} {} {}",
                        e.title,
                        e.filename,
                        phys_lbl,
                        study_lbl,
                        e.dim_label,
                        e.materials.join(" ")
                    )
                    .to_lowercase();
                    q_toks.iter().all(|tok| hay.contains(tok))
                })
                .collect();
            let mut chosen_example: Option<Example> = None;
            egui::ScrollArea::vertical()
                .id_salt("all_examples_grid")
                .max_height(260.0)
                .show(ui, |ui| {
                    if filtered.is_empty() {
                        ui.label(kit::muted(ui, "No examples match this filter."));
                    } else {
                        let cols = if ui.available_width() >= 560.0 { 2 } else { 1 };
                        let card_w =
                            (ui.available_width() - (cols as f32 - 1.0) * 10.0) / cols as f32;
                        for row in filtered.chunks(cols) {
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing.x = 10.0;
                                for e in row {
                                    let short_title =
                                        e.title.split('(').next().unwrap_or(&e.title).trim();
                                    let phys_lbl =
                                        crate::fmt::physics_sub_label(&e.physics, &e.study);
                                    let study_lbl =
                                        crate::fmt::human_study_name(&e.physics, &e.study);
                                    let resp = egui::Frame::new()
                                        .fill(theme::card(&ctx))
                                        .stroke(egui::Stroke::new(1.0, theme::line(&ctx)))
                                        .corner_radius(10)
                                        .inner_margin(egui::Margin::same(10))
                                        .show(ui, |ui| {
                                            ui.set_width((card_w - 22.0).max(160.0));
                                            ui.set_min_height(74.0);
                                            ui.label(RichText::new(short_title).strong());
                                            ui.label(
                                                kit::muted(ui, format!("{phys_lbl} · {study_lbl}"))
                                                    .size(12.0),
                                            );
                                            ui.add_space(4.0);
                                            ui.horizontal_wrapped(|ui| {
                                                kit::readonly_chip(ui, &e.dim_label);
                                                for mat in e.materials.iter().take(3) {
                                                    kit::chip(ui, mat.as_str());
                                                }
                                            });
                                        })
                                        .response;
                                    let click = ui.interact(
                                        resp.rect,
                                        ui.scope_id().with(("ex_card", &e.filename)),
                                        egui::Sense::click(),
                                    );
                                    if click.hovered() {
                                        ui.painter().rect_stroke(
                                            resp.rect,
                                            10.0,
                                            egui::Stroke::new(1.5, theme::accent(&ctx)),
                                            egui::StrokeKind::Inside,
                                        );
                                    }
                                    if click.clicked() {
                                        chosen_example = Some((*e).clone());
                                    }
                                }
                            });
                            ui.add_space(6.0);
                        }
                    }
                });
            if let Some(e) = chosen_example {
                let base = e.title.split('(').next().unwrap_or(&e.title).trim();
                let title = if self.shell.new.title.trim().is_empty() {
                    self.default_new_title(base)
                } else {
                    self.shell.new.title.trim().to_string()
                };
                self.new_draft(&title, Start::Example(e.path));
                self.shell.new = Default::default();
                ctx.data_mut(|d| d.remove::<NewDialogExtra>(extra_id));
                return;
            }
        }
        ctx.data_mut(|d| d.insert_temp(extra_id, extra));
    }

    fn create_from_template(&mut self) {
        let extra_id = egui::Id::unique("nyx_new_dialog_extra");
        let extra = self
            .ctx
            .data(|d| d.get_temp::<NewDialogExtra>(extra_id))
            .unwrap_or_default();
        let tpl_idx = self.shell.new.template.min(TEMPLATES.len() - 1);
        let user_title = self.shell.new.title.trim().to_string();

        match TEMPLATES[tpl_idx] {
            (t, _, Some(prefix)) => {
                let Some(e) = template_example(prefix) else {
                    self.set_error("The example for this card was not found: the `examples` folder is missing (set NYX_EXAMPLES).");
                    return;
                };
                let name = if user_title.is_empty() {
                    self.default_new_title(t)
                } else {
                    user_title
                };
                self.new_draft(&name, Start::Example(e.path));
            }
            (_, _, None) => {
                let (preset_label, preset_phys, preset_study) = BLANK_PRESETS
                    .get(extra.blank_preset)
                    .copied()
                    .unwrap_or(("EM waves", "ems", ""));
                let phys = if self.shell.new.physics.is_empty() {
                    preset_phys.to_string()
                } else {
                    self.shell.new.physics.clone()
                };
                let study = if phys == preset_phys {
                    preset_study
                } else {
                    ""
                };
                let dim = if self.shell.new.three_d && extra.blank_dim == BlankDim::TwoD {
                    BlankDim::ThreeDSwept
                } else if !self.shell.new.three_d && extra.blank_dim != BlankDim::TwoD {
                    BlankDim::TwoD
                } else {
                    extra.blank_dim
                };
                let base_name = if phys == preset_phys {
                    preset_label.to_string()
                } else {
                    self.physics_name(&phys)
                };
                let name = if user_title.is_empty() {
                    self.default_new_title(&base_name)
                } else {
                    user_title
                };
                self.new_draft(
                    &name,
                    Start::Blank {
                        physics: phys.clone(),
                        three_d: dim != BlankDim::TwoD,
                    },
                );
                if !study.is_empty() || dim == BlankDim::ThreeDSolid {
                    let v = examples::blank_with(&phys, study, dim);
                    if !v.is_null() {
                        if let Ok(json_str) = serde_json::to_string_pretty(&v) {
                            if self
                                .cmd("project_load", serde_json::json!({ "json": json_str }))
                                .is_some()
                            {
                                self.doc = crate::state::Doc::default();
                                self.results.clear();
                                self.current = None;
                                self.show_results = false;
                                self.convergence = None;
                                self.study_params_cache.clear();
                                self.geom_ui = Default::default();
                                self.adopt();
                                self.project_path = None;
                                self.tab = crate::state::Tab::Geometry;
                                if let Some((wid, _)) = self.shell.loaded.clone() {
                                    let spec = self.spec_json().unwrap_or(json_str);
                                    if let Some(w) = self.shell.open.get_mut(&wid) {
                                        w.spec0 = spec.clone();
                                        w.draft_spec = spec.clone();
                                        w.last_hash = crate::shell::spec_key(&spec);
                                    }
                                }
                                self.rebuild_mesh();
                            }
                        }
                    }
                }
            }
        }
        self.shell.new = Default::default();
        self.ctx.data_mut(|d| d.remove::<NewDialogExtra>(extra_id));
    }

    // ------------------------------------------------------------------------------------------------------ palette

    fn sheet_palette(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let r = ui.add(
            egui::TextEdit::singleline(&mut self.shell.palette_q)
                .font(egui::TextStyle::Heading)
                .hint_text("Search workflows, runs and commands")
                .desired_width(f32::INFINITY)
                .margin(egui::Margin::symmetric(12, 10)),
        );
        r.request_focus();
        ui.add_space(8.0);
        let q = nyx_engine::facade::store::search::Query::parse(&self.shell.palette_q);
        let entries = self.shell.entries.clone();
        let hits = nyx_engine::facade::store::search::search(&q, &entries);
        let mut open: Option<String> = None;
        let mut go: Option<crate::menu::Act> = None;
        if !q.is_empty() {
            kit::label_caps(ui, "Workflows and experiments", "");
            if hits.is_empty() {
                ui.label(kit::muted(
                    ui,
                    "No workflow matches. Hidden and done ones are searched too.",
                ));
            }
            for h in hits.iter().take(8) {
                let e = &entries[h.index];
                let rect = ui.horizontal(|ui| {
                    ui.vertical(|ui| {
                        ui.label(RichText::new(&e.wf.title).strong());
                        ui.label(
                            kit::muted(
                                ui,
                                format!(
                                    "matches {} · {}",
                                    h.reasons.join(" · "),
                                    crate::fmt::plural(e.wf.experiments.len(), "experiment")
                                ),
                            )
                            .size(12.5),
                        );
                    });
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.label(kit::muted(
                            ui,
                            format!(
                                "{} · {}",
                                if e.wf.status == nyx_engine::facade::store::Status::Done {
                                    "done"
                                } else {
                                    "active"
                                },
                                ago(e.wf.touched_secs(), now_secs())
                            ),
                        ))
                    });
                });
                let resp = ui.interact(
                    rect.response.rect,
                    ui.scope_id().with(("ph", &e.wf.id)),
                    egui::Sense::click(),
                );
                if resp.hovered() {
                    ui.painter().rect_filled(
                        rect.response.rect,
                        6.0,
                        theme::tint(&ctx).gamma_multiply(0.6),
                    );
                }
                if resp.clicked() {
                    open = Some(e.wf.id.clone());
                }
            }
            let runs = nyx_engine::facade::store::search::run_hits(&q, &entries, &hits, 5);
            if !runs.is_empty() {
                ui.add_space(6.0);
                kit::label_caps(ui, "Runs", "");
                for r in runs {
                    ui.horizontal(|ui| {
                        ui.label(kit::mono(r.run.split('_').next().unwrap_or(&r.run)));
                        ui.label(&r.what);
                        ui.label(kit::muted(ui, &entries[r.index].wf.title));
                    });
                }
            }
            ui.add_space(8.0);
            ui.label(kit::muted(
                ui,
                format!("Understood as: {}", q.understood().join(" · ")),
            ));
        }
        ui.add_space(8.0);
        let q_raw = self.shell.palette_q.clone();
        let matching_actions: Vec<&crate::menu::Item> = crate::menu::ACTIONS
            .iter()
            .filter(|it| it.act != crate::menu::Act::Palette && action_matches_query(it, &q_raw))
            .collect();
        if !q_raw.trim().is_empty() && ctx.input(|i| i.key_pressed(egui::Key::Enter)) {
            if let Some(first) = matching_actions.first() {
                go = Some(first.act);
            } else if let Some(h) = hits.first() {
                open = Some(entries[h.index].wf.id.clone());
            }
        }
        ui.columns(2, |cols| {
            kit::label_caps(&mut cols[0], "Do something", "");
            if matching_actions.is_empty() {
                cols[0].label(kit::muted(&cols[0], "No matching command."));
            }
            let mut spot: Option<&'static str> = None;
            for it in &matching_actions {
                let label = if it.keys.is_empty() {
                    it.label.to_string()
                } else {
                    format!("{}  ({})", it.label, it.keys)
                };
                let r = cols[0].link(label);
                if r.hovered() || r.has_focus() {
                    spot = crate::commands::by_menu_act(it.act).map(|s| s.id);
                }
                if r.clicked() {
                    go = Some(it.act);
                }
            }
            if spot.is_none() && !q_raw.trim().is_empty() {
                spot = matching_actions
                    .first()
                    .and_then(|it| crate::commands::by_menu_act(it.act))
                    .map(|s| s.id);
            }
            crate::commands::set_spotlight(&ctx, spot);
            kit::label_caps(&mut cols[1], "Browse what nyx can do", "");
            let ui = &mut cols[1];
            let browse: [(&str, &[(&str, crate::menu::Act)]); 3] = [
                (
                    "MODEL",
                    &[
                        ("Use-case templates", crate::menu::Act::New),
                        ("Geometry & parameters", crate::menu::Act::ShowGeometry),
                        ("Materials & regions", crate::menu::Act::ShowMaterials),
                    ],
                ),
                (
                    "PHYSICS AND STUDY",
                    &[
                        ("Mesh preview & rebuild", crate::menu::Act::BuildMesh),
                        ("Physics & conditions", crate::menu::Act::ShowPhysics),
                        ("Study, wavelength & solver", crate::menu::Act::ShowStudy),
                        ("Parameter sweep", crate::menu::Act::ShowSweep),
                        ("Mesh convergence check", crate::menu::Act::CheckConvergence),
                    ],
                ),
                (
                    "RESULTS AND SCRIPTS",
                    &[
                        ("Field, modes & summary", crate::menu::Act::ShowResults),
                        ("Runs table, plot & compare", crate::menu::Act::ShowRuns),
                        (
                            "Script (.nys) editor & runner",
                            crate::menu::Act::ScriptEditor,
                        ),
                        ("Export as .nys script", crate::menu::Act::ExportScript),
                    ],
                ),
            ];
            for (area, items) in browse {
                ui.add_space(4.0);
                ui.label(RichText::new(area).monospace().strong());
                ui.horizontal_wrapped(|ui| {
                    for (idx, (label, act)) in items.iter().enumerate() {
                        if idx > 0 {
                            ui.label(kit::muted(ui, "·"));
                        }
                        if ui.link(*label).clicked() {
                            go = Some(*act);
                        }
                    }
                });
            }
        });
        if let Some(id) = open {
            self.shell.sheet = Sheet::None;
            self.open_tab(&id, true);
        }
        if let Some(act) = go {
            // an entry that opens another sheet replaces the palette; the others close it first
            if !matches!(
                act,
                crate::menu::Act::New
                    | crate::menu::Act::About
                    | crate::menu::Act::Versions
                    | crate::menu::Act::Share
            ) {
                self.shell.sheet = Sheet::None;
            }
            self.do_act(&ctx, act);
        }
    }

    // ------------------------------------------------------------------------------------------------------ versions

    fn sheet_versions(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let Page::Workflow(id) = self.shell.page.clone() else {
            self.shell.sheet = Sheet::None;
            return;
        };
        let Some(w) = self.shell.open.get(&id) else {
            return;
        };
        let Some(d) = &w.dir else { return };
        let hist = d.history();
        let title = d.wf.title.clone();
        let runs_all: Vec<nyx_engine::facade::store::runs::RunRecord> =
            d.wf.experiments
                .iter()
                .flat_map(|e| d.runs(&e.id).0)
                .collect();
        let root = d.root.clone();
        let sel = self
            .shell
            .version_sel
            .unwrap_or_else(|| hist.last().map(|v| v.n).unwrap_or(0));
        let selected_ver = hist.iter().find(|v| v.n == sel).cloned();
        let new_proj = selected_ver
            .as_ref()
            .and_then(|v| d.read_frozen(&v.spec_hash).ok())
            .and_then(|t| serde_json::from_str::<Value>(&t).ok());
        let old_proj = selected_ver
            .as_ref()
            .and_then(|v| v.prev_hash.as_deref())
            .and_then(|h| d.read_frozen(h).ok())
            .and_then(|t| serde_json::from_str::<Value>(&t).ok());

        let mut restore = None;
        let mut fork = None;
        let mut name: Option<(u32, String)> = None;
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                ui.label(kit::title("Versions", 36.0));
                ui.label(kit::muted(
                    ui,
                    format!(
                        "{title} · every change to the setup is kept. Nothing here is ever lost."
                    ),
                ));
            });
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| {
                if kit::primary(ui, "Name this version").clicked()
                    && !self.shell.version_name.trim().is_empty()
                {
                    name = Some((sel, self.shell.version_name.clone()));
                }
                ui.add(
                    egui::TextEdit::singleline(&mut self.shell.version_name)
                        .hint_text("Name for the selected version")
                        .desired_width(220.0),
                );
                if kit::ghost(ui, "Open folder").clicked() {
                    self.reveal(&root);
                }
            });
        });
        ui.add_space(8.0);
        ui.columns(2, |cols| {
            let ui = &mut cols[0];
            egui::ScrollArea::vertical().max_height(420.0).show(ui, |ui| {
                for v in hist.iter().rev() {
                    let on = v.n == sel;
                    let nruns = runs_all.iter().filter(|r| r.version == v.n).count();
                    let r = egui::Frame::new().fill(if on { theme::tint(&ctx) } else { theme::card(&ctx) }).stroke(egui::Stroke::new(if on { 1.5 } else { 1.0 }, if on { theme::accent(&ctx) } else { theme::line(&ctx) })).corner_radius(12).inner_margin(egui::Margin::same(12)).show(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.horizontal(|ui| {
                            let head = match (&v.name, v.n == hist.last().map(|x| x.n).unwrap_or(0)) {
                                (Some(n), _) => format!("v{} · {n}", v.n),
                                (None, true) => format!("v{} · now", v.n),
                                _ => format!("v{}", v.n),
                            };
                            ui.label(RichText::new(head).strong().size(16.0));
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| ui.label(kit::muted(ui, format!("{} · {}", if v.kind == VersionKind::Named { "named" } else { "auto" }, ago(nyx_engine::facade::store::util::parse_iso(&v.t).unwrap_or(0), now_secs())))));
                        });
                        ui.label(v.summary.as_str());
                        ui.label(kit::muted(ui, format!("{} recorded on this version", crate::fmt::plural(nruns, "run"))).size(12.5));
                    });
                    if ui.interact(r.response.rect, ui.scope_id().with(("ver", v.n)), egui::Sense::click()).clicked() {
                        self.shell.version_sel = Some(v.n);
                    }
                    ui.add_space(4.0);
                }
            });
            let ui = &mut cols[1];
            if let Some(v) = &selected_ver {
                let prev = v.n.saturating_sub(1);
                kit::label_caps(ui, &format!("What changed in v{}", v.n), &if prev > 0 { format!("from the version before it in this experiment ({})", v.experiment) } else { String::new() });
                kit::plain_card(ui, |ui| {
                    ui.set_width(ui.available_width());
                    egui::ScrollArea::vertical().max_height(260.0).show(ui, |ui| {
                        if v.changes.is_empty() {
                            ui.label(kit::mono(if v.prev_hash.is_none() { "Created.\nThe first version of this experiment." } else { "No change in the setup." }));
                        } else {
                            let grouped = group_version_changes(
                                &v.changes,
                                self.engine.registry(),
                                old_proj.as_ref(),
                                new_proj.as_ref(),
                            );
                            for (tab_name, entries) in grouped {
                                if entries.is_empty() {
                                    continue;
                                }
                                ui.label(RichText::new(tab_name.to_uppercase()).size(11.5).strong().color(theme::accent(&ctx)));
                                for (label, detail, raw_path) in entries {
                                    ui.horizontal_wrapped(|ui| {
                                        ui.label(RichText::new(label).strong().size(12.5)).on_hover_text(&raw_path);
                                        ui.label(kit::mono(detail).size(12.0));
                                    });
                                }
                                ui.add_space(4.0);
                            }
                        }
                    });
                    ui.add_space(4.0);
                    ui.label(kit::muted(ui, format!("Runs on this version keep the numbers they were solved with ({}).", crate::fmt::plural(runs_all.iter().filter(|r| r.version == v.n).count(), "run"))).size(12.5));
                });
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    if ui.button(format!("Restore this version (adds v{})", hist.last().map(|x| x.n + 1).unwrap_or(1))).clicked() {
                        restore = Some(v.n);
                    }
                    if ui.button("Fork from here").clicked() {
                        fork = Some(v.clone());
                    }
                });
                ui.add_space(6.0);
                kit::plain_card(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.label(RichText::new("Works with git too").strong());
                    ui.label(kit::muted(ui, "The workflow is a plain folder. A generated .gitignore leaves out meshes and heavy results, so git init in the folder just works. nyx never needs git to run.").size(12.5));
                });
            }
        });
        if let Some((n, text)) = name {
            let r = self
                .shell
                .open
                .get_mut(&id)
                .and_then(|w| w.dir.as_mut())
                .map(|d| d.name_version(n, &text));
            if let Some(Err(e)) = r {
                self.set_error(e);
            }
            self.shell.version_name.clear();
        }
        if let Some(n) = restore {
            self.flush();
            let r = self
                .shell
                .open
                .get_mut(&id)
                .and_then(|w| w.dir.as_mut())
                .map(|d| d.restore(n));
            match r {
                Some(Ok((eid, _))) => {
                    self.shell.sheet = Sheet::None;
                    self.shell.loaded = None;
                    self.load_experiment(&id, &eid);
                    self.status = format!("Restored v{n} as a new version");
                }
                Some(Err(e)) => self.set_error(e),
                None => {}
            }
        }
        if let Some(v) = fork {
            let r = self.shell.open.get_mut(&id).and_then(|w| {
                let d = w.dir.as_mut()?;
                let spec = d.read_frozen(&v.spec_hash).ok()?;
                Some(d.add_experiment(&format!("Fork of v{}", v.n), &spec, Some(&v.experiment)))
            });
            match r {
                Some(Ok(eid)) => {
                    self.shell.sheet = Sheet::None;
                    self.refresh_entries();
                    self.load_experiment(&id, &eid);
                }
                Some(Err(e)) => self.set_error(e),
                None => self.set_error("Could not read that version's setup"),
            }
        }
    }

    // ------------------------------------------------------------------------------------------------------ share

    fn compute_share_sizes(
        &self,
        d: &WorkflowDir,
        only_opt: Option<&[String]>,
        exclude: &[String],
    ) -> [(ShareLevel, u64); 3] {
        let mut sizes = nyx_engine::facade::store::archive::sizes(d, only_opt).unwrap_or([
            (ShareLevel::Recipe, 0),
            (ShareLevel::Results, 0),
            (ShareLevel::Meshes, 0),
        ]);
        let mut wf = d.wf.clone();
        if let Some(only) = only_opt {
            wf.experiments.retain(|e| only.contains(&e.id));
        }
        wf.pinned = false;
        wf.scripts_approved = false;
        let wf_bytes = serde_json::to_string_pretty(&wf)
            .map(|s| s.len() as u64)
            .unwrap_or(0);
        let excluded_bytes: u64 = exclude
            .iter()
            .map(|rel| {
                std::fs::metadata(d.root.join(rel))
                    .map(|m| m.len())
                    .unwrap_or(0)
            })
            .sum();
        for (_, sz) in &mut sizes {
            *sz = sz.saturating_add(wf_bytes).saturating_sub(excluded_bytes);
        }
        sizes
    }

    fn sheet_share(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let Page::Workflow(id) = self.shell.page.clone() else {
            self.shell.sheet = Sheet::None;
            return;
        };
        self.flush();
        let Some(w) = self.shell.open.get(&id) else {
            return;
        };
        let Some(d) = &w.dir else {
            ui.label(kit::title("Share this workflow", 34.0));
            ui.label(kit::muted(
                ui,
                "Nothing is saved yet. Change something first, then share.",
            ));
            return;
        };
        if self.shell.share_level == ShareLevel::Meshes {
            self.shell.share_level = ShareLevel::Recipe;
        }
        let only = vec![w.exp.clone()];
        let only_opt: Option<&[String]> = if self.shell.share_only_current {
            Some(&only)
        } else {
            None
        };
        let run_count: usize = d.wf.experiments.iter().map(|e| e.runs.count).sum();
        let mut exclude_sorted = self.shell.share_exclude.clone();
        exclude_sorted.sort();
        let cache_key = ShareSizeKey {
            wf_id: id.clone(),
            version: d.wf.version,
            run_count,
            only_current: self.shell.share_only_current,
            exp: w.exp.clone(),
            exclude: exclude_sorted,
            exports_len: self.exports.len(),
        };
        let cache_id = egui::Id::unique("nyx_share_size_cache");
        let cached = ctx.data(|data| data.get_temp::<ShareSizeCache>(cache_id));
        let sizes = match cached {
            Some(c)
                if c.key == cache_key
                    && (self.exports.is_empty() || c.computed_at.elapsed().as_secs_f32() < 1.5) =>
            {
                c.sizes
            }
            _ => {
                let s = self.compute_share_sizes(d, only_opt, &self.shell.share_exclude);
                ctx.data_mut(|data| {
                    data.insert_temp(
                        cache_id,
                        ShareSizeCache {
                            key: cache_key,
                            sizes: s,
                            computed_at: std::time::Instant::now(),
                        },
                    );
                });
                s
            }
        };
        let recipe_size = sizes
            .iter()
            .find(|(l, _)| *l == ShareLevel::Recipe)
            .map(|(_, s)| *s)
            .unwrap_or(0);
        let results_size = sizes
            .iter()
            .find(|(l, _)| *l == ShareLevel::Results)
            .map(|(_, s)| *s)
            .unwrap_or(0);
        let heavy_bytes = results_size.saturating_sub(recipe_size);
        let exporting_results = self
            .exports
            .values()
            .any(|p| std::path::Path::new(p).starts_with(&d.root));
        if heavy_bytes == 0 && self.shell.share_level == ShareLevel::Results {
            self.shell.share_level = ShareLevel::Recipe;
        }

        let n_exp = d.wf.experiments.len();
        let exp_title =
            d.wf.experiment(&w.exp)
                .map(|e| e.title.clone())
                .unwrap_or_default();
        let script_names = nyx_engine::facade::store::archive::scripts_of(d);
        let scripts = script_names
            .iter()
            .filter(|s| !self.shell.share_exclude.contains(s))
            .count();
        let paths = nyx_engine::facade::store::archive::count_personal_paths(d);
        let file_name = format!("{}.nyx", nyx_engine::facade::store::util::slug(&d.wf.title));
        let strip = self.shell.settings().strip_paths;
        let exclude = self.shell.share_exclude.clone();
        let mut save = None;
        ui.label(kit::title("Share this workflow", 34.0));
        ui.label(kit::muted(ui, "One small file. The other person opens it in nyx and it rebuilds the setup on their machine."));
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            if kit::pill(
                ui,
                !self.shell.share_only_current,
                format!(
                    "Whole workflow · {}",
                    crate::fmt::plural(n_exp, "experiment")
                ),
            )
            .clicked()
            {
                self.shell.share_only_current = false;
            }
            if kit::pill(
                ui,
                self.shell.share_only_current,
                format!("Only {exp_title}"),
            )
            .clicked()
            {
                self.shell.share_only_current = true;
            }
        });
        ui.add_space(8.0);
        for (lvl, size) in sizes {
            if lvl == ShareLevel::Meshes {
                continue;
            }
            let enabled = lvl != ShareLevel::Results || heavy_bytes > 0;
            let on = self.shell.share_level == lvl;
            let subtitle = match lvl {
                ShareLevel::Recipe => "Geometry, materials, mesh and solver settings, run table, versions, notes. Recommended.",
                ShareLevel::Results if heavy_bytes > 0 => "Adds the saved result files, so they can look without re-solving.",
                ShareLevel::Results if exporting_results => "Exporting results… heavy result files are still being written.",
                ShareLevel::Results => "No saved result files yet.",
                ShareLevel::Meshes => "",
            };
            let clicked = ui
                .add_enabled_ui(enabled, |ui| {
                    let r = egui::Frame::new()
                        .fill(if on {
                            theme::tint(&ctx)
                        } else {
                            theme::card(&ctx)
                        })
                        .stroke(egui::Stroke::new(
                            if on { 1.5 } else { 1.0 },
                            if on {
                                theme::accent(&ctx)
                            } else {
                                theme::line(&ctx)
                            },
                        ))
                        .corner_radius(12)
                        .inner_margin(egui::Margin::same(12))
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.horizontal(|ui| {
                                ui.vertical(|ui| {
                                    ui.label(RichText::new(lvl.name()).strong().size(16.0));
                                    ui.label(kit::muted(ui, subtitle).size(12.5));
                                });
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| ui.label(kit::mono(human(size))),
                                );
                            });
                        });
                    ui.interact(
                        r.response.rect,
                        ui.scope_id().with(("lvl", lvl.name())),
                        egui::Sense::click(),
                    )
                    .clicked()
                })
                .inner;
            if enabled && clicked {
                self.shell.share_level = lvl;
            }
            ui.add_space(4.0);
        }
        ui.columns(2, |cols| {
            kit::plain_card(&mut cols[0], |ui| {
                ui.set_width(ui.available_width());
                ui.label(kit::mono("INCLUDED").strong());
                for l in ["geometry and materials", "mesh and solver settings", "run table, versions", "notes and tags"] {
                    ui.label(kit::mono(format!("+ {l}")));
                }
                ui.label(kit::mono("- meshes (rebuilt on the other side)"));
                ui.label(kit::mono(if self.shell.share_level == ShareLevel::Recipe { "- heavy result files" } else { "+ heavy result files" }));
            });
            kit::plain_card(&mut cols[1], |ui| {
                ui.set_width(ui.available_width());
                ui.label(RichText::new("CHECK BEFORE SENDING").size(12.5).strong());
                if script_names.is_empty() {
                    ui.label("No custom scripts are included.");
                } else {
                    ui.label("Custom scripts. They stay switched off until the recipient approves them; untick any you do not want to send.");
                    for s in &script_names {
                        let mut on = !self.shell.share_exclude.contains(s);
                        if ui.checkbox(&mut on, s.as_str()).changed() {
                            if on { self.shell.share_exclude.retain(|x| x != s); } else { self.shell.share_exclude.push(s.clone()); }
                        }
                    }
                    ui.label(kit::muted(ui, format!("{scripts} of {} will be sent.", script_names.len())).size(12.5));
                }
                ui.label(kit::muted(ui, if strip { format!("Personal paths are reduced to file names ({paths} found).") } else { format!("Personal paths are kept as they are ({paths} found); turn on stripping in Settings.") }));
            });
        });
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            if kit::ghost(ui, "Zip whole folder")
                .on_hover_text("Everything including result files, as a plain .zip")
                .clicked()
            {
                save = Some(("zip", ShareLevel::Meshes, false));
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if kit::primary(ui, "Save .nyx").clicked() {
                    save = Some(("nyx", self.shell.share_level, strip));
                }
                ui.label(kit::mono(format!("Output: {file_name}")));
            });
        });
        if !self.shell.share_msg.is_empty() {
            ui.label(RichText::new(&self.shell.share_msg).color(theme::success(ui.ctx())));
        }
        if let Some((ext, level, strip)) = save {
            let Some(path) = rfd::FileDialog::new()
                .add_filter(ext, &[ext])
                .set_file_name(if ext == "zip" {
                    file_name.replace(".nyx", ".zip")
                } else {
                    file_name.clone()
                })
                .save_file()
            else {
                return;
            };
            let d = self.shell.open.get(&id).and_then(|w| w.dir.as_ref());
            let r = d.map(|d| {
                nyx_engine::facade::store::archive::export_file(
                    d,
                    &ExportOptions {
                        level,
                        only: only_opt,
                        strip_paths: strip,
                        exclude: &exclude,
                    },
                    &path,
                )
            });
            match r {
                Some(Ok(n)) => {
                    self.shell.share_msg = format!("Saved {} ({})", path.display(), human(n))
                }
                Some(Err(e)) => self.set_error(e),
                None => {}
            }
        }
    }

    // ------------------------------------------------------------------------------------------------------ open a received file

    fn sheet_open(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let Some((path, ins)) = self.shell.open_file.clone() else {
            self.shell.sheet = Sheet::None;
            return;
        };
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("file.nyx")
            .to_string();
        ui.label(kit::title("Open a shared workflow", 34.0));
        ui.label(kit::mono(format!(
            "{name} · {} · {}",
            human(ins.file_bytes),
            ins.level.map(|l| l.name()).unwrap_or("unknown level")
        )));
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            if ins.intact {
                kit::badge(
                    ui,
                    theme::raised(&ctx),
                    theme::success(&ctx),
                    "File is intact",
                );
            } else {
                kit::badge(
                    ui,
                    theme::raised(&ctx),
                    theme::danger(&ctx),
                    "File cannot be opened",
                );
            }
            if !ins.nyx_version.is_empty() {
                kit::badge(
                    ui,
                    theme::raised(&ctx),
                    theme::success(&ctx),
                    format!("Made with nyx {}", ins.nyx_version),
                );
            }
            if !ins.scripts.is_empty() {
                kit::badge(
                    ui,
                    theme::warm(&ctx),
                    theme::activity_text(&ctx),
                    format!(
                        "{}, off until you approve",
                        crate::fmt::plural(ins.scripts.len(), "script")
                    ),
                );
            }
        });
        ui.add_space(8.0);
        if !ins.problems.is_empty() {
            kit::card(ui, theme::raised(&ctx), theme::danger(&ctx), 12, |ui| {
                ui.set_width(ui.available_width());
                ui.label(
                    RichText::new("This file was not opened")
                        .strong()
                        .color(theme::danger(ui.ctx())),
                );
                for p in &ins.problems {
                    ui.label(p);
                }
                ui.label(kit::muted(ui, "Nothing was written to your disk.").size(12.5));
            });
            ui.add_space(8.0);
            if ui.button("Close").clicked() {
                self.shell.sheet = Sheet::None;
            }
            return;
        }
        ui.columns(2, |cols| {
            kit::plain_card(&mut cols[0], |ui| {
                ui.set_width(ui.available_width());
                ui.label(RichText::new("WHAT IS INSIDE").size(12.5).strong());
                ui.label(RichText::new(&ins.title).strong().size(17.0));
                ui.label(&ins.summary);
                ui.label(kit::mono(format!("{} · {} recorded", crate::fmt::plural(ins.experiments, "experiment"), crate::fmt::plural(ins.runs, "run"))));
                ui.label(kit::mono(format!("{} versions", ins.versions)));
                ui.label(kit::mono(format!("tags  {}", ins.tags.join("  "))));
            });
            kit::plain_card(&mut cols[1], |ui| {
                ui.set_width(ui.available_width());
                ui.label(RichText::new("NOT INCLUDED, REBUILT HERE").size(12.5).strong());
                ui.label("Meshes and fields. nyx meshes and solves them again on this computer from the recipe.");
                ui.label(kit::muted(ui, format!("Unpacked size {}.", human(ins.unpacked_bytes))).size(12.5));
            });
        });
        ui.add_space(8.0);
        if !ins.scripts.is_empty() {
            ui.label(kit::muted(ui, format!("Scripts: {}. They stay off; nothing runs until you approve it in the workflow.", ins.scripts.join(", "))).size(12.5));
        }
        let dest = self
            .shell
            .ws
            .as_ref()
            .map(|w| w.root.display().to_string())
            .unwrap_or_default();
        ui.horizontal(|ui| {
            ui.label(kit::muted(ui, "Save in"));
            ui.label(kit::mono(dest));
        });
        ui.add_space(8.0);
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if kit::primary(ui, "Open as new workflow").clicked() {
                let root = self.shell.ws.as_ref().map(|w| w.root.clone());
                if let Some(root) = root {
                    match nyx_engine::facade::store::archive::import(
                        &path,
                        &root,
                        &Limits::default(),
                    ) {
                        Ok(d) => {
                            let id = d.wf.id.clone();
                            self.shell.sheet = Sheet::None;
                            self.refresh_entries();
                            self.open_tab(&id, true);
                            self.status = format!("Opened {} as a new workflow", d.wf.title);
                        }
                        Err(e) => self.set_error(e),
                    }
                }
            }
            if ui.button("Just look, do not save").clicked() {
                self.shell.sheet = Sheet::None;
            }
        });
    }

    // ------------------------------------------------------------------------------------------------------ about

    /// The version, the licence and what the fonts are (no font is shipped with nyx; the fonts inside egui keep their own licences).
    fn sheet_about(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        ui.label(kit::title("nyx", 42.0));
        ui.label(RichText::new("creative chaos.").font(theme::title(20.0)));
        ui.label(kit::muted(
            ui,
            format!(
                "Version {}. Finite-element photonics and phononics.",
                env!("CARGO_PKG_VERSION")
            ),
        ));
        ui.add_space(10.0);
        kit::label_caps(ui, "Updates & feedback", "");
        if let Some(ws) = &mut self.shell.ws {
            let mut auto = ws.settings.check_updates;
            if ui
                .checkbox(
                    &mut auto,
                    "Check for updates automatically (once daily, GitHub Releases only)",
                )
                .changed()
            {
                ws.settings.check_updates = auto;
                let _ = ws.save_settings();
            }
        }
        let status = self.updater.status.clone();
        let checking = matches!(status, crate::update::UpdateStatus::Checking);
        let mut do_check = false;
        let mut do_install = false;
        let mut open_notes: Option<String> = None;
        let mut open_feedback = false;
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(
                    !checking,
                    egui::Button::new(if checking { "Checking…" } else { "Check now" }),
                )
                .clicked()
            {
                do_check = true;
            }
            match &status {
                crate::update::UpdateStatus::Idle => {
                    ui.label(
                        kit::muted(ui, "Checks GitHub Releases over HTTPS with zero telemetry.")
                            .size(12.5),
                    );
                }
                crate::update::UpdateStatus::Checking => {
                    ui.spinner();
                    ui.label(kit::muted(ui, "Checking GitHub Releases…").size(12.5));
                }
                crate::update::UpdateStatus::UpToDate => {
                    kit::status(ui, kit::State::Done, "Up to date");
                }
                crate::update::UpdateStatus::Available(rel) => {
                    ui.label(
                        RichText::new(format!("v{} available", rel.version))
                            .color(theme::accent(&ctx))
                            .strong(),
                    );
                    if kit::primary(ui, "Install update").clicked() {
                        do_install = true;
                    }
                    if kit::ghost(ui, "Release notes").clicked() {
                        open_notes = Some(rel.html_url.clone());
                    }
                }
                crate::update::UpdateStatus::Failed(err) => {
                    ui.label(RichText::new(err).color(theme::danger(&ctx)).size(12.5));
                }
            }
            if kit::ghost(ui, "Send feedback…").clicked() {
                open_feedback = true;
            }
        });
        if let Some(note) = &self.updater.install_note {
            ui.label(kit::muted(ui, note).size(12.5));
        }
        if do_check {
            self.check_for_updates_now();
        }
        if do_install {
            let fallback_url = match &self.updater.status {
                crate::update::UpdateStatus::Available(rel) => rel.html_url.clone(),
                _ => crate::update::RELEASES_HTML_URL.to_string(),
            };
            match crate::update::launch_self_update() {
                Ok(()) => {
                    self.updater.install_note =
                        Some("Launched nyx-setup update in the background.".into());
                }
                Err(msg) => {
                    self.updater.install_note = Some(msg);
                    ctx.open_url(egui::OpenUrl::new_tab(fallback_url));
                }
            }
        }
        if let Some(url) = open_notes {
            ctx.open_url(egui::OpenUrl::new_tab(url));
        }
        if open_feedback {
            self.user_feedback.status_msg = None;
            self.shell.sheet = Sheet::Feedback;
        }
        ui.add_space(10.0);
        kit::label_caps(ui, "Licence", "");
        ui.label("nyx is dual licensed: you may use it under the GNU Affero General Public License, version 3, or under a commercial licence, whichever you choose.");
        ui.label("Copyright (C) 2026 p-j-r. nyx comes with ABSOLUTELY NO WARRANTY, to the extent permitted by law. You may convey it under the terms of the AGPL; the full text is the file LICENSE that comes with nyx and https://www.gnu.org/licenses/agpl-3.0.html. NOTICE lists the parts that keep their own licences (ported solver and mesher modules in femcore: BSD-2-Clause).");
        ui.add_space(10.0);
        kit::label_caps(ui, "Fonts", "");
        ui.label("Text and numbers: Inter and JetBrains Mono when installed (not shipped with nyx), otherwise Segoe UI and Cascadia or Consolas.");
        ui.label("Fallback fonts inside egui (Ubuntu-Light, Hack, NotoEmoji, emoji-icon-font) keep their own licences; see the egui project.");
    }

    // ------------------------------------------------------------------------------------------------------ settings

    pub fn settings_ui(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let Some(ws) = &self.shell.ws else { return };
        let mut s = ws.settings.clone();
        let root = ws.root.clone();
        let before = s.clone();
        let mut go_back = false;
        let mut reveal_root = false;
        let mut pick_workspace = false;
        let mut reset_workspace = false;
        let (resolved_ws, ws_source) =
            nyx_engine::facade::store::workspace::resolve_workspace_root_with_source();
        let ws_source_label =
            if ws_source == nyx_engine::facade::store::workspace::WorkspaceSource::Env {
                "NYX_WORKSPACE env"
            } else if root != resolved_ws {
                "CLI --workspace override"
            } else if ws_source == nyx_engine::facade::store::workspace::WorkspaceSource::Config {
                "custom config"
            } else {
                "default"
            };
        let ws_notice = self.shell.workspace_changed_notice.clone();
        let ws_err = self.shell.workspace_error.clone();
        let mut do_check_update = false;
        let mut do_install_update = false;
        let mut open_release_url: Option<String> = None;
        let mut open_feedback = false;
        let active_solves_busy = self.job.is_some() || !self.activity().is_idle();
        let mut compute_prefs_changed = false;
        let mut start_compute_cal = false;
        let compute_ui = &mut self.compute_ui;
        let update_status = self.updater.status.clone();
        let update_install_note = self.updater.install_note.clone();
        let (auto_base, eff_zoom) = crate::shell::resolve_effective_scale(
            "auto",
            s.zoom,
            self.shell.display_phys,
            crate::shell::nyx_scale_env(),
            self.shell.script_scale,
        );
        let auto_label = if (eff_zoom - auto_base).abs() > 0.01 && s.scale_mode == "auto" {
            format!(
                "Automatic ({:.0}%, now {:.0}%)",
                auto_base * 100.0,
                eff_zoom * 100.0
            )
        } else {
            format!("Automatic ({:.0}%)", auto_base * 100.0)
        };

        egui::CentralPanel::default().frame(egui::Frame::new().fill(theme::page(&ctx)).inner_margin(egui::Margin::symmetric(40, 24))).show(ui, |ui| {
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                ui.horizontal(|ui| {
                    if kit::ghost(ui, "← Back").clicked() {
                        go_back = true;
                    }
                    ui.add_space(8.0);
                    ui.vertical(|ui| {
                        ui.label(kit::title("Settings", 42.0));
                        ui.label(kit::muted(ui, "Only what you would actually change. Everything else picks a good default."));
                    });
                });
                ui.add_space(10.0);

                let mut render_left = |ui: &mut egui::Ui, s: &mut nyx_engine::facade::store::Settings| {
                    kit::plain_card(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(RichText::new("WHERE THINGS LIVE").size(12.5).strong());
                        ui.label(kit::mono(root.display().to_string()));
                        ui.label(kit::muted(ui, format!("Source: {ws_source_label}")).size(12.5));
                        ui.label(kit::muted(ui, "One folder per workflow. Back it up like any folder, or set NYX_WORKSPACE to override.").size(12.5));
                        if crate::shell::is_wsl() {
                            ui.label(kit::muted(ui, "Under WSL, the default workspace lives inside Linux ~/Documents/nyx (separate from Windows unless configured or overridden with NYX_WORKSPACE).").size(12.5));
                        }
                        ui.horizontal_wrapped(|ui| {
                            if ui.link("Open in file manager").clicked() {
                                reveal_root = true;
                            }
                            let env_locked = ws_source == nyx_engine::facade::store::workspace::WorkspaceSource::Env;
                            if ui
                                .add_enabled(!env_locked, egui::Button::new("Change folder…"))
                                .on_disabled_hover_text("Overridden by the NYX_WORKSPACE environment variable.")
                                .clicked()
                            {
                                pick_workspace = true;
                            }
                            if ws_source == nyx_engine::facade::store::workspace::WorkspaceSource::Config
                                && ui.link("Reset to default").clicked()
                            {
                                reset_workspace = true;
                            }
                        });
                        if let Some(ref msg) = ws_notice {
                            ui.label(RichText::new(msg).color(theme::accent(&ctx)).size(12.5));
                        }
                        if let Some(ref err) = ws_err {
                            ui.label(RichText::new(err).color(ui.visuals().error_fg_color).size(12.5));
                        }
                    });
                    ui.add_space(10.0);
                    kit::plain_card(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(RichText::new("INSTALLATION / BINARY").size(12.5).strong());
                        let (exe_opt, origin) = crate::shell::current_binary_origin();
                        let exe_display = exe_opt
                            .map(|p| p.display().to_string())
                            .unwrap_or_else(|| "unknown".into());
                        let prov = nyx_engine::provenance::build_provenance();
                        let dirty = if prov.git_dirty { " (dirty)" } else { "" };
                        ui.label(kit::mono(exe_display));
                        ui.label(
                            kit::muted(
                                ui,
                                format!(
                                    "Origin: {} · v{} · commit {}{dirty}",
                                    origin.label(),
                                    env!("CARGO_PKG_VERSION"),
                                    prov.git_commit,
                                ),
                            )
                            .size(12.5),
                        );
                    });
                    ui.add_space(10.0);
                    kit::plain_card(ui, |ui| {
                        use nyx_engine::facade::store::compute::{
                            derive_compute_plan, CalibrationConfidence, ComputeEnvOverrides, ComputeMode,
                        };
                        use nyx_engine::facade::store::hardware::{format_hardware_summary, PowerSource};

                        ui.set_width(ui.available_width());
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("COMPUTING").size(12.5).strong());
                            if compute_ui.prefs.has_manual_overrides() {
                                kit::readonly_chip(ui, "Custom");
                            }
                        });
                        ui.label(kit::muted(ui, format_hardware_summary(&compute_ui.hw)).size(12.5));
                        ui.add_space(4.0);

                        for (mode, title) in [
                            (ComputeMode::Interactive, "Keep PC Smooth"),
                            (ComputeMode::Balanced, "Balanced (Recommended)"),
                            (ComputeMode::Dedicated, "Max Performance"),
                        ] {
                            if ui.radio_value(&mut compute_ui.prefs.mode, mode, title).changed() {
                                compute_prefs_changed = true;
                            }
                            ui.horizontal(|ui| {
                                ui.add_space(20.0);
                                ui.label(kit::muted(ui, mode.description()).size(12.0));
                            });
                        }

                        let env_overrides = ComputeEnvOverrides::detect();
                        let plan = derive_compute_plan(&compute_ui.hw, Some(&compute_ui.prefs), &env_overrides);
                        ui.add_space(4.0);
                        ui.label(RichText::new(compute_plan_sentence(&plan)).size(12.5));

                        ui.add_space(4.0);
                        let cal_running = compute_ui.cal_rx.is_some();
                        ui.horizontal_wrapped(|ui| {
                            let btn_text = if cal_running { "Calibrating…" } else { "Calibrate (~2s)" };
                            let resp = ui.add_enabled(!cal_running && !active_solves_busy, egui::Button::new(btn_text));
                            let resp = if active_solves_busy {
                                resp.on_disabled_hover_text("Finish or cancel active solves before measuring memory speed.")
                            } else {
                                resp.on_hover_text("Runs a 2-second memory bandwidth check to tune parallel solves for your hardware.")
                            };
                            if resp.clicked() {
                                start_compute_cal = true;
                            }
                            let cal_note = if cal_running {
                                "Checking system memory speed..."
                            } else if let Some(ref cal) = compute_ui.prefs.calibration {
                                match (cal.confidence, cal.power_source) {
                                    (CalibrationConfidence::High, _) => "Calibrated",
                                    (CalibrationConfidence::Noisy, PowerSource::Battery) => {
                                        "Calibrated on battery — will re-check automatically on AC power"
                                    }
                                    (CalibrationConfidence::Noisy, _) => {
                                        "Noisy check — will re-check automatically when idle"
                                    }
                                    (CalibrationConfidence::TopologyOnly, _) => "Automatic (topology-based)",
                                }
                            } else {
                                "Automatic (not yet calibrated)"
                            };
                            ui.label(kit::muted(ui, cal_note).size(12.0));
                        });
                        if let Some(ref err) = compute_ui.cal_error {
                            ui.label(RichText::new(err).color(theme::danger(&ctx)).size(12.0));
                        }

                        let active_env: Vec<String> = plan
                            .active_overrides
                            .iter()
                            .filter(|o| !o.source.starts_with("Settings"))
                            .map(|o| format!("{}={}", o.source, o.value))
                            .collect();
                        if !active_env.is_empty() {
                            ui.label(
                                RichText::new(format!("Environment override active: {}", active_env.join(", ")))
                                    .color(theme::accent(&ctx))
                                    .size(12.0),
                            );
                        }

                        ui.collapsing("Technical details", |ui| {
                            let total_gb = (compute_ui.hw.total_ram_bytes as f64) / (1024.0 * 1024.0 * 1024.0);
                            let free_gb = (compute_ui.hw.avail_ram_bytes as f64) / (1024.0 * 1024.0 * 1024.0);
                            let budget_gb = (plan.memory_budget_bytes as f64) / (1024.0 * 1024.0 * 1024.0);
                            ui.label(
                                kit::muted(
                                    ui,
                                    format!(
                                        "Topology: {} logical CPUs, {} physical cores, {} NUMA node(s)",
                                        compute_ui.hw.logical_cpus, compute_ui.hw.physical_cores, compute_ui.hw.numa_nodes
                                    ),
                                )
                                .size(12.0),
                            );
                            ui.label(
                                kit::muted(
                                    ui,
                                    format!("Memory: {total_gb:.1} GB total, {free_gb:.1} GB free, {budget_gb:.1} GB queue budget"),
                                )
                                .size(12.0),
                            );
                            ui.label(
                                kit::muted(
                                    ui,
                                    format!(
                                        "Effective plan: {} parallel slots, {} solo threads ({} solver factor threads), {} threads/slot",
                                        plan.max_concurrent_solves,
                                        plan.single_job_threads,
                                        plan.single_job_factor_threads,
                                        plan.slot_threads
                                    ),
                                )
                                .size(12.0),
                            );
                            if let Some(ref cal) = compute_ui.prefs.calibration {
                                ui.label(
                                    kit::muted(
                                        ui,
                                        format!(
                                            "Bandwidth measurement: peak {:.1} GB/s, sweet spot {} threads, jitter {:.1}%",
                                            cal.bw_peak_gbps,
                                            cal.bw_knee_threads,
                                            cal.jitter_cv * 100.0
                                        ),
                                    )
                                    .size(12.0),
                                );
                            }
                        });

                        ui.collapsing("Advanced overrides", |ui| {
                            let max_cap = compute_ui.hw.logical_cpus.clamp(1, 32);
                            let mut custom_slots = compute_ui.prefs.max_concurrent_solves.is_some();
                            ui.horizontal(|ui| {
                                ui.label("Max parallel solves");
                                if ui.checkbox(&mut custom_slots, "Custom").changed() {
                                    compute_ui.prefs.max_concurrent_solves =
                                        if custom_slots { Some(plan.max_concurrent_solves.clamp(1, 8)) } else { None };
                                    compute_prefs_changed = true;
                                }
                                if let Some(ref mut v) = compute_ui.prefs.max_concurrent_solves {
                                    if ui.add(egui::DragValue::new(v).range(1..=8)).changed() {
                                        compute_prefs_changed = true;
                                    }
                                } else {
                                    kit::readonly_chip(ui, "Automatic");
                                }
                            });
                            let mut custom_threads = compute_ui.prefs.max_threads.is_some();
                            ui.horizontal(|ui| {
                                ui.label("Max CPU threads per solve");
                                if ui.checkbox(&mut custom_threads, "Custom").changed() {
                                    compute_ui.prefs.max_threads =
                                        if custom_threads { Some(plan.single_job_threads.clamp(1, max_cap)) } else { None };
                                    compute_prefs_changed = true;
                                }
                                if let Some(ref mut v) = compute_ui.prefs.max_threads {
                                    if ui.add(egui::DragValue::new(v).range(1..=max_cap)).changed() {
                                        compute_prefs_changed = true;
                                    }
                                } else {
                                    kit::readonly_chip(ui, "Automatic");
                                }
                            });
                            if compute_ui.prefs.has_manual_overrides() && kit::ghost(ui, "Reset to automatic").clicked() {
                                compute_ui.prefs.max_concurrent_solves = None;
                                compute_ui.prefs.max_threads = None;
                                compute_ui.prefs.factor_threads = None;
                                compute_prefs_changed = true;
                            }
                        });
                    });
                    ui.add_space(10.0);
                    kit::plain_card(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(RichText::new("SHARING").size(12.5).strong());
                        ui.horizontal(|ui| {
                            ui.label("Default level");
                            let shown = if s.share_default == ShareLevel::Meshes {
                                ShareLevel::Recipe.name()
                            } else {
                                s.share_default.name()
                            };
                            egui::ComboBox::from_id_salt("share_default").selected_text(shown).show_ui(ui, |ui| {
                                for l in [ShareLevel::Recipe, ShareLevel::Results] {
                                    ui.selectable_value(&mut s.share_default, l, l.name());
                                }
                            });
                        });
                        ui.checkbox(&mut s.strip_paths, "Strip personal paths");
                        ui.horizontal(|ui| {
                            ui.label("Run shared scripts");
                            kit::readonly_chip(ui, "ask first");
                        });
                    });
                    ui.add_space(10.0);
                    kit::plain_card(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(RichText::new("UPDATES & FEEDBACK").size(12.5).strong());
                        ui.horizontal(|ui| {
                            ui.label("Current version");
                            kit::readonly_chip(ui, concat!("v", env!("CARGO_PKG_VERSION")));
                        });
                        ui.checkbox(
                            &mut s.check_updates,
                            "Check for updates automatically (once daily, GitHub Releases only)",
                        );
                        let checking = matches!(update_status, crate::update::UpdateStatus::Checking);
                        ui.horizontal_wrapped(|ui| {
                            if ui
                                .add_enabled(!checking, egui::Button::new(if checking { "Checking…" } else { "Check now" }))
                                .clicked()
                            {
                                do_check_update = true;
                            }
                            match &update_status {
                                crate::update::UpdateStatus::Idle => {
                                    ui.label(
                                        kit::muted(ui, "Zero telemetry. Respects NYX_OFFLINE and NYX_NO_UPDATE_CHECK.")
                                            .size(12.5),
                                    );
                                }
                                crate::update::UpdateStatus::Checking => {
                                    ui.spinner();
                                    ui.label(kit::muted(ui, "Checking GitHub Releases…").size(12.5));
                                }
                                crate::update::UpdateStatus::UpToDate => {
                                    kit::status(ui, kit::State::Done, "Up to date");
                                }
                                crate::update::UpdateStatus::Available(rel) => {
                                    ui.label(
                                        RichText::new(format!("v{} available", rel.version))
                                            .color(theme::accent(&ctx))
                                            .strong(),
                                    );
                                    if kit::primary(ui, "Install update").clicked() {
                                        do_install_update = true;
                                    }
                                    if ui.link("Release notes").clicked() {
                                        open_release_url = Some(rel.html_url.clone());
                                    }
                                }
                                crate::update::UpdateStatus::Failed(err) => {
                                    ui.label(RichText::new(err).color(theme::danger(&ctx)).size(12.5));
                                }
                            }
                        });
                        if let Some(note) = &update_install_note {
                            ui.label(kit::muted(ui, note).size(12.5));
                        }
                        ui.add_space(6.0);
                        ui.separator();
                        ui.add_space(4.0);
                        ui.horizontal_wrapped(|ui| {
                            if kit::ghost(ui, "Send feedback…").clicked() {
                                open_feedback = true;
                            }
                            ui.label(
                                kit::muted(ui, "Quick pulse or detailed feedback with live opt-in preview.").size(12.5),
                            );
                        });
                    });
                };

                let render_right = |ui: &mut egui::Ui, s: &mut nyx_engine::facade::store::Settings, app_classic: &mut bool, app_status: &mut String, app_sheet: &mut Sheet| {
                    kit::plain_card(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(RichText::new("DASHBOARD TIDY-UP").size(12.5).strong());
                        ui.horizontal(|ui| {
                            ui.label("Hide after untouched");
                            ui.add(egui::DragValue::new(&mut s.hide_after_days).range(1..=365).suffix(" days"));
                        });
                        ui.horizontal(|ui| {
                            ui.label("Cards on the dashboard");
                            ui.add(egui::DragValue::new(&mut s.dashboard_cap).range(3..=60));
                        });
                        let mut keep = s.keep_heavy.is_some();
                        ui.horizontal(|ui| {
                            ui.label("Delete old heavy files");
                            if ui.checkbox(&mut keep, "keep the newest").changed() {
                                s.keep_heavy = if keep { Some(5) } else { None };
                            }
                            if let Some(n) = &mut s.keep_heavy {
                                ui.add(egui::DragValue::new(n).range(1..=1000).suffix(" per experiment"));
                            }
                        });
                        ui.label(kit::muted(ui, "Hidden workflows are still found by search. Nothing is deleted without asking; starred runs and every run record are always kept.").size(12.5));
                    });
                    ui.add_space(10.0);
                    kit::plain_card(ui, |ui| {
                        ui.set_width(ui.available_width());
                        ui.label(RichText::new("UNITS AND LOOK").size(12.5).strong());
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Theme");
                            for (t, l) in [("system", "Follow system"), ("light", "Light"), ("dark", "Dark")] {
                                if ui.selectable_label(s.theme == t, l).clicked() {
                                    s.theme = t.into();
                                }
                            }
                        });
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Interface size");
                            for (t, l) in [
                                ("auto", auto_label.as_str()),
                                ("100%", "100%"),
                                ("125%", "125%"),
                                ("150%", "150%"),
                                ("175%", "175%"),
                                ("200%", "200%"),
                            ] {
                                if ui.selectable_label(s.scale_mode == t, l).clicked() {
                                    s.scale_mode = t.into();
                                    s.zoom = 1.0;
                                }
                            }
                        });
                        ui.label(kit::muted(ui, "Automatic picks a legible scale on high-DPI screens. Use Ctrl+= / Ctrl+- to zoom or Ctrl+0 to reset (NYX_SCALE overrides from the environment).").size(12.5));
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Contrast");
                            for (t, l) in [("auto", "Follow system"), ("standard", "Standard"), ("high", "High")] {
                                if ui.selectable_label(s.contrast == t, l).clicked() {
                                    s.contrast = t.into();
                                }
                            }
                        });
                        ui.label(kit::muted(ui, "High contrast: stronger edges on every control. Follow system reads the Windows High Contrast setting; on other systems it stays standard.").size(12.5));
                        ui.checkbox(&mut s.reduce_motion, "Reduce motion (no sliding progress bar, no easing)");
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Control labels");
                            for (compact, l) in [
                                (false, "Standard (default)"),
                                (true, "Compact icons"),
                            ] {
                                if ui.selectable_label(s.compact_labels == compact, l).clicked() {
                                    s.compact_labels = compact;
                                }
                            }
                        });
                        ui.label(kit::muted(ui, "Standard keeps visible text labels beside primary header icons. Compact hides secondary header labels; press F1 anytime to inspect every icon.").size(12.5));
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Canvas");
                            for (t, l) in [("dark", "Always dark"), ("theme", "Follow the look")] {
                                if ui.selectable_label(s.canvas == t, l).clicked() {
                                    s.canvas = t.into();
                                }
                            }
                        });
                        ui.label(kit::muted(ui, "The canvas is the background of the model and the plots. Dark is the default also in a light window; the region colours are chosen for the canvas that is drawn.").size(12.5));
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Colour regions by");
                            for (t, l) in [("material", "Material"), ("region", "Region")] {
                                if ui.selectable_label(s.region_colouring == t, l).clicked() {
                                    s.region_colouring = t.into();
                                }
                            }
                        });
                        ui.label(kit::muted(ui, "Material: regions of one material share a colour. Region: every region has its own. Eight colours are solid, the next eight are hatched, further regions are grey; the number chip and the legend always say which is which.").size(12.5));
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Length");
                            let len_display = match s.length_unit.as_str() {
                                "auto" => "Auto",
                                "um" => "µm",
                                other => other,
                            };
                            egui::ComboBox::from_id_salt("settings_length_unit")
                                .selected_text(len_display)
                                .show_ui(ui, |ui| {
                                    for (val, label) in [
                                        ("auto", "Auto (SI prefix)"),
                                        ("nm", "nm"),
                                        ("µm", "µm"),
                                        ("mm", "mm"),
                                        ("m", "m"),
                                    ] {
                                        ui.selectable_value(&mut s.length_unit, val.to_string(), label);
                                    }
                                });
                            ui.label("Frequency");
                            let freq_display = if s.frequency_unit == "auto" { "Auto" } else { s.frequency_unit.as_str() };
                            egui::ComboBox::from_id_salt("settings_freq_unit")
                                .selected_text(freq_display)
                                .show_ui(ui, |ui| {
                                    for (val, label) in [
                                        ("auto", "Auto (SI prefix)"),
                                        ("Hz", "Hz"),
                                        ("kHz", "kHz"),
                                        ("MHz", "MHz"),
                                        ("GHz", "GHz"),
                                        ("THz", "THz"),
                                    ] {
                                        ui.selectable_value(&mut s.frequency_unit, val.to_string(), label);
                                    }
                                });
                        });
                        ui.label(kit::muted(ui, "Display units for inspector values and runs; numbers are always stored in SI.").size(12.5));
                        if ui.checkbox(app_classic, "Use the classic layout (menus and tab bar)").changed() {
                            *app_status = "Layout changed.".into();
                        }
                        if ui.link("About nyx and licences").clicked() {
                            *app_sheet = Sheet::About;
                        }
                    });
                };

                if ui.available_width() >= 780.0 {
                    ui.columns(2, |cols| {
                        render_left(&mut cols[0], &mut s);
                        render_right(&mut cols[1], &mut s, &mut self.shell.classic, &mut self.status, &mut self.shell.sheet);
                    });
                } else {
                    render_left(ui, &mut s);
                    ui.add_space(10.0);
                    render_right(ui, &mut s, &mut self.shell.classic, &mut self.status, &mut self.shell.sheet);
                }
            });
        });
        if reveal_root {
            self.reveal(&root);
        }
        if compute_prefs_changed {
            self.save_compute_preferences();
        }
        if start_compute_cal {
            self.start_compute_calibration();
        }
        if pick_workspace {
            if let Some(dir) = rfd::FileDialog::new().pick_folder() {
                match nyx_engine::facade::store::workspace::write_configured_workspace(Some(&dir)) {
                    Ok(_) => {
                        self.shell.workspace_error = None;
                        self.shell.workspace_changed_notice = Some(format!(
                            "Workspace updated to {}. Restart nyx to use the new folder.",
                            dir.display()
                        ));
                    }
                    Err(e) => {
                        self.shell.workspace_error = Some(e);
                    }
                }
            }
        }
        if reset_workspace {
            match nyx_engine::facade::store::workspace::write_configured_workspace(None) {
                Ok(_) => {
                    self.shell.workspace_error = None;
                    self.shell.workspace_changed_notice =
                        Some("Workspace reset to default. Restart nyx to apply.".into());
                }
                Err(e) => {
                    self.shell.workspace_error = Some(e);
                }
            }
        }
        if do_check_update {
            self.check_for_updates_now();
        }
        if do_install_update {
            let fallback_url = match &self.updater.status {
                crate::update::UpdateStatus::Available(rel) => rel.html_url.clone(),
                _ => crate::update::RELEASES_HTML_URL.to_string(),
            };
            match crate::update::launch_self_update() {
                Ok(()) => {
                    self.updater.install_note =
                        Some("Launched nyx-setup update in the background.".into());
                }
                Err(msg) => {
                    self.updater.install_note = Some(msg);
                    ctx.open_url(egui::OpenUrl::new_tab(fallback_url));
                }
            }
        }
        if let Some(url) = open_release_url {
            ctx.open_url(egui::OpenUrl::new_tab(url));
        }
        if open_feedback {
            self.user_feedback.status_msg = None;
            self.shell.sheet = Sheet::Feedback;
        }
        if s != before {
            ctx.request_repaint(); // `sync_look` applies the look at the start of the next frame
            if let Some(ws) = &mut self.shell.ws {
                ws.settings = s;
                if let Err(e) = ws.save_settings() {
                    self.set_error(e);
                }
            }
            self.refresh_entries();
        }
        if go_back {
            let prev =
                ctx.data(|d| d.get_temp::<Page>(egui::Id::unique("nyx_last_non_settings_page")));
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
    }
}

// ------------------------------------------------------------------------------------------------------ syntax, diagnostics, diff & version helpers

/// Parses 1-based `(line, message)` pairs from `check_msg` and `output` diagnostic strings.
pub(crate) fn parse_error_lines(
    check_msg: &Option<Result<String, String>>,
    output: &Option<Result<String, String>>,
) -> Vec<(usize, String)> {
    let mut by_line: BTreeMap<usize, String> = BTreeMap::new();
    for res in [check_msg, output].into_iter().flatten() {
        let Err(err) = res else { continue };
        for raw_line in err.lines() {
            let line_str = raw_line.trim();
            if line_str.is_empty() {
                continue;
            }
            if let Some(ln) = extract_line_number(line_str) {
                by_line
                    .entry(ln)
                    .and_modify(|e| {
                        if !e.contains(line_str) {
                            e.push('\n');
                            e.push_str(line_str);
                        }
                    })
                    .or_insert_with(|| line_str.to_string());
            }
        }
    }
    by_line.into_iter().collect()
}

fn extract_line_number(s: &str) -> Option<usize> {
    // Pattern 1: `line 12` (case-insensitive, e.g. `File "script.nys", line 12, in ...`)
    let lower = s.to_ascii_lowercase();
    let mut search_from = 0;
    while let Some(pos) = lower[search_from..].find("line ") {
        let idx = search_from + pos;
        let boundary_ok =
            idx == 0 || matches!(lower.as_bytes()[idx - 1], b' ' | b',' | b'(' | b'\t');
        if boundary_ok {
            let rest = &s[idx + 5..];
            let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            if let Ok(n) = digits.parse::<usize>() {
                if n > 0 {
                    return Some(n);
                }
            }
        }
        search_from = idx + 5;
    }
    // Pattern 2: `<script>:<line>: ...`
    for (i, ch) in s.char_indices() {
        if ch == ':' && i > 1 {
            let prefix = &s[..i];
            if prefix.ends_with("http")
                || prefix.ends_with("https")
                || (prefix.len() == 1 && prefix.chars().all(|c| c.is_ascii_alphabetic()))
            {
                continue;
            }
            let rest = &s[i + 1..];
            let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            if !digits.is_empty() && rest[digits.len()..].starts_with(':') {
                if let Ok(n) = digits.parse::<usize>() {
                    if n > 0 {
                        return Some(n);
                    }
                }
            }
        }
    }
    None
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum DiffLine {
    Same(String),
    Del(String),
    Add(String),
}

/// Computes a line-level LCS diff between `old` and `new`.
fn lcs_line_diff(old: &str, new: &str) -> Vec<DiffLine> {
    let a: Vec<&str> = old.lines().collect();
    let b: Vec<&str> = new.lines().collect();
    let (m, n) = (a.len(), b.len());
    let mut dp = vec![vec![0usize; n + 1]; m + 1];
    for i in (0..m).rev() {
        for j in (0..n).rev() {
            dp[i][j] = if a[i] == b[j] {
                dp[i + 1][j + 1] + 1
            } else {
                dp[i + 1][j].max(dp[i][j + 1])
            };
        }
    }
    let mut out = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < m && j < n {
        if a[i] == b[j] {
            out.push(DiffLine::Same(a[i].to_string()));
            i += 1;
            j += 1;
        } else if dp[i + 1][j] >= dp[i][j + 1] {
            out.push(DiffLine::Del(a[i].to_string()));
            i += 1;
        } else {
            out.push(DiffLine::Add(b[j].to_string()));
            j += 1;
        }
    }
    while i < m {
        out.push(DiffLine::Del(a[i].to_string()));
        i += 1;
    }
    while j < n {
        out.push(DiffLine::Add(b[j].to_string()));
        j += 1;
    }
    out
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct ParseCacheKey {
    text_hash: u64,
    text_len: usize,
    has_commands: bool,
}

#[derive(Clone)]
struct ParseCacheEntry {
    key: ParseCacheKey,
    result: std::sync::Arc<nyx_script::highlight::HighlightResult>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct LayoutCacheKey {
    text_hash: u64,
    text_len: usize,
    is_dark: bool,
    high_contrast: bool,
    font_size_bits: u32,
    error_lines_fp: u64,
    has_commands: bool,
}

#[derive(Clone)]
struct LayoutCacheEntry {
    key: LayoutCacheKey,
    job: egui::text::LayoutJob,
}

fn hash_bytes(s: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    s.hash(&mut h);
    h.finish()
}

fn hash_error_lines(lines: &BTreeSet<usize>) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    for &ln in lines {
        ln.hash(&mut h);
    }
    h.finish()
}

fn cached_highlight_parse(
    ctx: &egui::Context,
    text: &str,
    commands: Option<&std::collections::HashSet<String>>,
) -> std::sync::Arc<nyx_script::highlight::HighlightResult> {
    let key = ParseCacheKey {
        text_hash: hash_bytes(text),
        text_len: text.len(),
        has_commands: commands.is_some(),
    };
    let id = egui::Id::unique("nyx_nys_parse_cache");
    if let Some(entry) = ctx.data(|d| d.get_temp::<ParseCacheEntry>(id)) {
        if entry.key == key {
            return entry.result;
        }
    }
    let result = std::sync::Arc::new(nyx_script::highlight::highlight(text, commands));
    ctx.data_mut(|d| {
        d.insert_temp(
            id,
            ParseCacheEntry {
                key,
                result: std::sync::Arc::clone(&result),
            },
        )
    });
    result
}

fn merge_error_lines(
    text: &str,
    check_errors: &[(usize, String)],
    diagnostics: &[nyx_script::highlight::DiagnosticSpan],
) -> BTreeMap<usize, String> {
    let mut map: BTreeMap<usize, String> = BTreeMap::new();
    if !diagnostics.is_empty() {
        let mut line_starts = vec![0usize];
        for (i, &b) in text.as_bytes().iter().enumerate() {
            if b == b'\n' {
                line_starts.push(i + 1);
            }
        }
        for d in diagnostics {
            let off = d.range.start.min(text.len());
            let ln = line_starts.partition_point(|&s| s <= off).max(1);
            map.entry(ln)
                .and_modify(|e| {
                    if !e.contains(&d.message) {
                        e.push('\n');
                        e.push_str(&d.message);
                    }
                })
                .or_insert_with(|| d.message.clone());
        }
    }
    // Check/run errors take priority over live parse diagnostics on the same line.
    for (ln, msg) in check_errors {
        map.insert(*ln, msg.clone());
    }
    map
}

fn clamp_floor_char(text: &str, mut idx: usize) -> usize {
    idx = idx.min(text.len());
    while idx > 0 && !text.is_char_boundary(idx) {
        idx -= 1;
    }
    idx
}

fn clamp_ceil_char(text: &str, mut idx: usize) -> usize {
    idx = idx.min(text.len());
    while idx < text.len() && !text.is_char_boundary(idx) {
        idx += 1;
    }
    idx
}

fn collect_underline_ranges(
    text: &str,
    diagnostics: &[nyx_script::highlight::DiagnosticSpan],
    error_lines: &BTreeSet<usize>,
) -> Vec<std::ops::Range<usize>> {
    let mut ranges: Vec<std::ops::Range<usize>> = Vec::new();
    for d in diagnostics {
        let s = clamp_floor_char(text, d.range.start);
        let e = clamp_ceil_char(text, d.range.end);
        if s < e {
            ranges.push(s..e);
        }
    }
    if !error_lines.is_empty() {
        let bytes = text.as_bytes();
        let mut line_no = 1usize;
        let mut line_start = 0usize;
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'\n' {
                if error_lines.contains(&line_no) {
                    let line_end = if i > line_start && bytes[i - 1] == b'\r' {
                        i - 1
                    } else {
                        i
                    };
                    if line_start < line_end {
                        ranges.push(line_start..line_end);
                    }
                }
                line_no += 1;
                line_start = i + 1;
            }
        }
        if line_start < bytes.len() && error_lines.contains(&line_no) {
            let line_end = if bytes.ends_with(b"\r") && bytes.len() > line_start {
                bytes.len() - 1
            } else {
                bytes.len()
            };
            if line_start < line_end {
                ranges.push(line_start..line_end);
            }
        }
    }
    if ranges.len() > 1 {
        ranges.sort_by_key(|r| (r.start, r.end));
        let mut merged: Vec<std::ops::Range<usize>> = Vec::with_capacity(ranges.len());
        for r in ranges {
            if let Some(last) = merged.last_mut() {
                if r.start <= last.end {
                    last.end = last.end.max(r.end);
                    continue;
                }
            }
            merged.push(r);
        }
        return merged;
    }
    ranges
}

fn build_highlight_layout_job(
    ctx: &egui::Context,
    text: &str,
    parsed: &nyx_script::highlight::HighlightResult,
    font: &egui::FontId,
    error_lines: &BTreeSet<usize>,
) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob {
        text: text.to_owned(),
        wrap: egui::text::TextWrapping {
            max_width: f32::INFINITY,
            ..Default::default()
        },
        ..Default::default()
    };
    let len = text.len();
    if len == 0 {
        return job;
    }

    let default_color = theme::text(ctx);
    let err_stroke = egui::Stroke::new(1.0, theme::danger(ctx));
    let underline_ranges = collect_underline_ranges(text, &parsed.diagnostics, error_lines);
    let spans = &parsed.spans;

    let mut span_idx = 0usize;
    let mut ul_idx = 0usize;
    let mut pos = 0usize;

    while pos < len {
        while span_idx < spans.len() && spans[span_idx].range.end <= pos {
            span_idx += 1;
        }
        while ul_idx < underline_ranges.len() && underline_ranges[ul_idx].end <= pos {
            ul_idx += 1;
        }

        let (in_gap, base_color, base_italics, base_ul, next_span_end) =
            if span_idx < spans.len() && spans[span_idx].range.start <= pos {
                let sp = &spans[span_idx];
                let fmt = theme::syntax_format(ctx, sp.class, font.clone());
                (false, fmt.color, fmt.italics, fmt.underline, sp.range.end)
            } else {
                let next_end = if span_idx < spans.len() {
                    spans[span_idx].range.start
                } else {
                    len
                };
                (true, default_color, false, egui::Stroke::NONE, next_end)
            };

        let (has_overlay_ul, next_ul_end) =
            if ul_idx < underline_ranges.len() && underline_ranges[ul_idx].start <= pos {
                (true, underline_ranges[ul_idx].end)
            } else {
                let next_end = if ul_idx < underline_ranges.len() {
                    underline_ranges[ul_idx].start
                } else {
                    len
                };
                (false, next_end)
            };

        let seg_end = next_span_end.min(next_ul_end).min(len);
        if seg_end <= pos {
            break;
        }

        let underline = if has_overlay_ul { err_stroke } else { base_ul };

        // Coalesce pure-whitespace non-underlined gaps into the preceding non-underlined section
        // so whitespace/newlines never fragment LayoutSections.
        let pos_idx = egui::text::ByteIndex(pos);
        let end_idx = egui::text::ByteIndex(seg_end);
        let merged_ws = in_gap
            && underline == egui::Stroke::NONE
            && text.as_bytes()[pos..seg_end]
                .iter()
                .all(|b| b.is_ascii_whitespace())
            && job.sections.last_mut().is_some_and(|last| {
                if last.byte_range.end == pos_idx && last.format.underline == egui::Stroke::NONE {
                    last.byte_range.end = end_idx;
                    true
                } else {
                    false
                }
            });

        if !merged_ws {
            let merged_same = job.sections.last_mut().is_some_and(|last| {
                if last.byte_range.end == pos_idx
                    && last.format.color == base_color
                    && last.format.italics == base_italics
                    && last.format.underline == underline
                {
                    last.byte_range.end = end_idx;
                    true
                } else {
                    false
                }
            });
            if !merged_same {
                job.sections.push(egui::text::LayoutSection {
                    leading_space: 0.0,
                    byte_range: pos_idx..end_idx,
                    format: egui::TextFormat {
                        font_id: font.clone(),
                        color: base_color,
                        italics: base_italics,
                        underline,
                        ..Default::default()
                    },
                });
            }
        }

        pos = seg_end;
    }

    job
}

/// Builds an unwrapped (`wrap.max_width = INFINITY`) syntax-highlighted `LayoutJob` using
/// `nyx_script::highlight` with 2-level memoization (parse cache + layout cache).
fn nys_highlight_layout(
    ctx: &egui::Context,
    text: &str,
    font: egui::FontId,
    error_lines: &BTreeSet<usize>,
    commands: Option<&std::collections::HashSet<String>>,
) -> egui::text::LayoutJob {
    let text_hash = hash_bytes(text);
    let look = theme::look(ctx);
    let key = LayoutCacheKey {
        text_hash,
        text_len: text.len(),
        is_dark: theme::is_dark(ctx),
        high_contrast: look.high_contrast,
        font_size_bits: font.size.to_bits(),
        error_lines_fp: hash_error_lines(error_lines),
        has_commands: commands.is_some(),
    };
    let layout_id = egui::Id::unique("nyx_nys_layout_cache");
    if let Some(entry) = ctx.data(|d| d.get_temp::<LayoutCacheEntry>(layout_id)) {
        if entry.key == key {
            return entry.job;
        }
    }
    let parsed = cached_highlight_parse(ctx, text, commands);
    let job = build_highlight_layout_job(ctx, text, &parsed, &font, error_lines);
    ctx.data_mut(|d| {
        d.insert_temp(
            layout_id,
            LayoutCacheEntry {
                key,
                job: job.clone(),
            },
        )
    });
    job
}

fn translate_mesh_field(field: &str) -> &'static str {
    match field {
        "h" => "Global element size",
        "adapt_scale" => "Adaptive scale",
        "physics_sizing" => "Physics-based sizing",
        "points_per_wavelength" => "Points per wavelength",
        "pml_mode" => "PML meshing mode",
        "structured_pml" => "Structured PML",
        "max_dev" => "Curve deviation limit",
        "curved" => "Curved elements",
        "gap_cells" => "Gap cells",
        "z_coarsen" => "Vertical z coarsening",
        "adapt_grade" => "Mesh gradation",
        "adapt_max_cells" => "Adaptive max cells",
        "max_cells" => "Max cells",
        "dz_min" => "Min z slab thickness",
        "max_z_slabs" => "Max z slabs",
        "z_growth_ratio" => "z slab growth ratio",
        "max_steiner_multiplier" => "Steiner point limit",
        "strict_mesh" => "Strict mesh checks",
        "singular_edges" => "Edge singularity enrichment",
        "quarter_point_xi" => "Quarter-point xi",
        "corner_grading" => "Corner grading",
        "target_tol" => "Target error tolerance",
        "adapt_passes" => "AMR passes",
        "adapt_rel_tol" => "AMR relative tolerance",
        "adapt_growth" => "AMR cell growth factor",
        "retain_amr_data" => "Retain AMR indicators",
        "active_domains" => "Active meshed regions",
        _ => "",
    }
}

fn find_param_label<'a>(params: &'a [ParamDesc], name: &str) -> Option<&'a str> {
    params
        .iter()
        .find(|p| p.name == name)
        .map(|p| p.label.as_str())
}

fn translate_version_change(
    c: &Change,
    registry: &nyx_engine::facade::physics::Registry,
    old_proj: Option<&Value>,
    new_proj: Option<&Value>,
) -> (&'static str, String) {
    let proj = new_proj.or(old_proj);
    let parts: Vec<&str> = c.path.split('.').collect();
    let (tab, label) = match parts.as_slice() {
        ["geometry", "dim"] => ("Geometry", "Dimension".to_string()),
        ["geometry", "features", idx_str, rest @ ..] => {
            let feat_name = idx_str
                .parse::<usize>()
                .ok()
                .and_then(|i| {
                    new_proj
                        .and_then(|p| {
                            p.get("geometry")?
                                .get("features")?
                                .get(i)?
                                .get("name")?
                                .as_str()
                        })
                        .or_else(|| {
                            old_proj.and_then(|p| {
                                p.get("geometry")?
                                    .get("features")?
                                    .get(i)?
                                    .get("name")?
                                    .as_str()
                            })
                        })
                })
                .map(str::to_string)
                .unwrap_or_else(|| format!("Feature {}", idx_str));
            let tail = if rest.is_empty() {
                String::new()
            } else {
                format!(" · {}", rest.join("."))
            };
            ("Geometry", format!("{feat_name}{tail}"))
        }
        ["geometry", "params", idx_str, rest @ ..] => {
            let pname = idx_str
                .parse::<usize>()
                .ok()
                .and_then(|i| {
                    new_proj
                        .and_then(|p| {
                            p.get("geometry")?
                                .get("params")?
                                .get(i)?
                                .get("name")?
                                .as_str()
                        })
                        .or_else(|| {
                            old_proj.and_then(|p| {
                                p.get("geometry")?
                                    .get("params")?
                                    .get(i)?
                                    .get("name")?
                                    .as_str()
                            })
                        })
                })
                .map(str::to_string)
                .unwrap_or_else(|| format!("Parameter {}", idx_str));
            let tail = if rest.is_empty() {
                String::new()
            } else {
                format!(" · {}", rest.join("."))
            };
            ("Geometry", format!("{pname}{tail}"))
        }
        ["geometry", rest @ ..] => ("Geometry", rest.join(".")),
        ["materials", name, rest @ ..] => {
            let tail = if rest.is_empty() {
                String::new()
            } else {
                format!(" · {}", rest.join("."))
            };
            ("Materials", format!("Project material {name}{tail}"))
        }
        ["strict_material_range"] => ("Materials", "Strict material temperature range".to_string()),
        ["mesh", "sweep", idx_str, field] => {
            let n = idx_str.parse::<usize>().map(|i| i + 1).unwrap_or(1);
            let f = match *field {
                "thickness" => "Thickness",
                "n" => "Elements",
                "fill" => "Fill region",
                "domain_offset" => "Domain offset",
                other => other,
            };
            ("Study & Mesh", format!("Sweep layer {n} · {f}"))
        }
        ["mesh", field, ..] => {
            let lbl = translate_mesh_field(field);
            (
                "Study & Mesh",
                if lbl.is_empty() {
                    format!("Mesh · {field}")
                } else {
                    lbl.to_string()
                },
            )
        }
        ["mesh_by_physics", phys, field, ..] => {
            let p_name = registry.get(phys).map(|p| p.name()).unwrap_or(phys);
            let lbl = translate_mesh_field(field);
            let f = if lbl.is_empty() { *field } else { lbl };
            ("Study & Mesh", format!("{p_name} mesh · {f}"))
        }
        ["coupled_loop", rest @ ..] => {
            ("Study & Mesh", format!("Coupled loop · {}", rest.join(".")))
        }
        ["physics" | "specs", idx_str, rest @ ..] => {
            let idx = idx_str.parse::<usize>().ok();
            let phys_obj = idx.and_then(|i| {
                new_proj
                    .and_then(|p| p.get("physics").or_else(|| p.get("specs"))?.get(i))
                    .or_else(|| {
                        old_proj.and_then(|p| p.get("physics").or_else(|| p.get("specs"))?.get(i))
                    })
            });
            let phys_id = phys_obj
                .and_then(|o| o.get("physics")?.as_str())
                .unwrap_or("");
            let phys_desc = registry.get(phys_id);
            let phys_prefix = phys_desc.map(|p| p.name()).filter(|_| {
                proj.and_then(|p| p.get("physics").or_else(|| p.get("specs"))?.as_array())
                    .is_some_and(|a| a.len() > 1)
            });
            let with_phys = |s: String| match phys_prefix {
                Some(pn) => format!("{pn} · {s}"),
                None => s,
            };
            match rest {
                ["materials", region, prop @ ..] => {
                    let tail = if prop.is_empty() {
                        String::new()
                    } else {
                        format!(" · {}", prop.join("."))
                    };
                    ("Materials", with_phys(format!("{region} material{tail}")))
                }
                ["bcs", bc_idx, bc_rest @ ..] => {
                    let bc_obj = bc_idx.parse::<usize>().ok().and_then(|j| {
                        new_proj
                            .and_then(|p| {
                                p.get("physics")
                                    .or_else(|| p.get("specs"))?
                                    .get(idx?)?
                                    .get("bcs")?
                                    .get(j)
                            })
                            .or_else(|| {
                                old_proj.and_then(|p| {
                                    p.get("physics")
                                        .or_else(|| p.get("specs"))?
                                        .get(idx?)?
                                        .get("bcs")?
                                        .get(j)
                                })
                            })
                    });
                    let bc_kind = bc_obj
                        .and_then(|b| b.get("kind")?.as_str())
                        .unwrap_or("condition");
                    let bc_on = bc_obj.and_then(|b| b.get("on")?.as_str()).unwrap_or("");
                    let bc_desc = phys_desc
                        .and_then(|p| p.bc_kinds().into_iter().find(|b| b.kind == bc_kind));
                    let bc_name = bc_desc.as_ref().map(|b| b.name.as_str()).unwrap_or(bc_kind);
                    let head = if bc_on.is_empty() {
                        bc_name.to_string()
                    } else {
                        format!("{bc_name} ({bc_on})")
                    };
                    let tail = match bc_rest {
                        ["params", param_name] => {
                            let pl = bc_desc
                                .as_ref()
                                .and_then(|b| find_param_label(&b.params, param_name))
                                .unwrap_or(param_name);
                            format!(" · {pl}")
                        }
                        [] => String::new(),
                        other => format!(" · {}", other.join(".")),
                    };
                    ("Conditions", with_phys(format!("{head}{tail}")))
                }
                ["study", "kind"] => ("Study & Mesh", with_phys("Study type".to_string())),
                ["study", "params", param_name, ..] => {
                    let study_kind = phys_obj
                        .and_then(|o| o.get("study")?.get("kind")?.as_str())
                        .unwrap_or("");
                    let study_desc = phys_desc
                        .and_then(|p| p.studies().into_iter().find(|s| s.kind == study_kind));
                    let lbl = study_desc
                        .as_ref()
                        .and_then(|s| find_param_label(&s.params, param_name))
                        .unwrap_or(param_name);
                    ("Study & Mesh", with_phys(lbl.to_string()))
                }
                ["order"] => ("Study & Mesh", with_phys("Element order".to_string())),
                ["params", param_name, ..] => {
                    let p_params = phys_desc.map(|p| p.params()).unwrap_or_default();
                    let lbl = find_param_label(&p_params, param_name).unwrap_or(param_name);
                    ("Study & Mesh", with_phys(lbl.to_string()))
                }
                other => ("Study & Mesh", with_phys(other.join("."))),
            }
        }
        ["title"] => ("General", "Workflow title".to_string()),
        ["active"] => ("General", "Active physics".to_string()),
        _ => ("General", c.path.clone()),
    };
    (tab, label)
}

#[allow(clippy::type_complexity)]
fn group_version_changes(
    changes: &[Change],
    registry: &nyx_engine::facade::physics::Registry,
    old_proj: Option<&Value>,
    new_proj: Option<&Value>,
) -> Vec<(&'static str, Vec<(String, String, String)>)> {
    const TABS: [&str; 5] = [
        "Geometry",
        "Materials",
        "Conditions",
        "Study & Mesh",
        "General",
    ];
    let mut by_tab: BTreeMap<&'static str, Vec<(String, String, String)>> = BTreeMap::new();
    for t in TABS {
        by_tab.insert(t, Vec::new());
    }
    for c in changes {
        let (tab, label) = translate_version_change(c, registry, old_proj, new_proj);
        let detail = match (&c.from, &c.to) {
            (Some(a), Some(b)) => format!("{a} → {b}"),
            (None, Some(b)) => format!("added: {b}"),
            (Some(a), None) => format!("removed (was {a})"),
            _ => String::new(),
        };
        by_tab
            .entry(tab)
            .or_default()
            .push((label, detail, c.path.clone()));
    }
    TABS.into_iter()
        .map(|t| (t, by_tab.remove(t).unwrap_or_default()))
        .collect()
}

fn action_matches_query(it: &crate::menu::Item, q_raw: &str) -> bool {
    let q = q_raw.trim().to_lowercase();
    if q.is_empty() {
        return true;
    }
    let hay = format!("{} {} {}", it.menu, it.label, it.keys).to_lowercase();
    let extra = match it.act {
        crate::menu::Act::ShowStudy => {
            "frequency wavelength modes eigenfrequency solver order p1 p2 target neff study"
        }
        crate::menu::Act::ShowPhysics => {
            "boundary boundaries condition conditions pml pec port source load constraint physics"
        }
        crate::menu::Act::ShowSweep => "sweep parameter range points batch",
        crate::menu::Act::ShowGeometry => {
            "geometry dimensions parameters width height thickness rect circle polygon cad step"
        }
        crate::menu::Act::ShowMaterials => {
            "material materials silicon silica sapphire refractive index epsilon conductivity"
        }
        crate::menu::Act::ShowResults => {
            "results field modes summary colours polarization poincare"
        }
        crate::menu::Act::ShowRuns => "analysis runs plot compare table filter export csv",
        crate::menu::Act::ScriptEditor => {
            "script .nys python monty code automate batch editor runfile"
        }
        crate::menu::Act::ExportScript => "export script .nys save code",
        crate::menu::Act::BuildMesh => "mesh remesh elements cells triangulation",
        crate::menu::Act::CheckConvergence => "convergence refine accuracy check error",
        crate::menu::Act::Compute => "compute solve run f5 start simulation",
        crate::menu::Act::ToggleOverview => "overview ledger readiness brief summary card",
        crate::menu::Act::ToggleDrawerTuck => "tuck hide collapse expand drawer sidebar edge tab",
        crate::menu::Act::ToggleSplitResults => "split dispersion plot side by side results",
        crate::menu::Act::ToggleTheme => "theme dark light editorial mode appearance",
        _ => "",
    };
    q.split_whitespace()
        .all(|tok| hay.contains(tok) || extra.contains(tok))
}

fn human(b: u64) -> String {
    let b = b as f64;
    if b < 1024.0 {
        format!("{b:.0} B")
    } else if b < 1024.0 * 1024.0 {
        format!("{:.0} KB", b / 1024.0)
    } else if b < 1024.0 * 1024.0 * 1024.0 {
        format!("{:.1} MB", b / 1024.0 / 1024.0)
    } else {
        format!("{:.2} GB", b / 1024.0 / 1024.0 / 1024.0)
    }
}

fn compute_plan_sentence(plan: &nyx_engine::facade::store::compute::ResolvedComputePlan) -> String {
    if plan.max_concurrent_solves > 1 {
        format!(
            "Currently runs up to {} experiments at once (~{} CPU threads each when sharing, ~{} when solo).",
            plan.max_concurrent_solves, plan.slot_threads, plan.single_job_threads
        )
    } else {
        format!(
            "Currently runs 1 experiment at a time (~{} CPU threads).",
            plan.single_job_threads
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn palette_query_filters_commands_and_synonyms() {
        let find = |q: &str| -> Vec<crate::menu::Act> {
            crate::menu::ACTIONS
                .iter()
                .filter(|it| it.act != crate::menu::Act::Palette && action_matches_query(it, q))
                .map(|it| it.act)
                .collect()
        };
        assert!(find("wavelength").contains(&crate::menu::Act::ShowStudy));
        assert!(find("freq").contains(&crate::menu::Act::ShowStudy));
        assert!(find(".nys").contains(&crate::menu::Act::ScriptEditor));
        assert!(find("material").contains(&crate::menu::Act::ShowMaterials));
        assert!(find("geom").contains(&crate::menu::Act::ShowGeometry));
        assert!(find("mesh").contains(&crate::menu::Act::BuildMesh));
    }

    #[test]
    fn nys_script_sheet_prefills_from_project() {
        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        assert!(!a.nys.open);
        a.open_nys_script();
        assert!(a.nys.open);
        assert!(
            !a.nys.code.trim().is_empty(),
            "prefilled with project_script"
        );
        let mut out = ctx.run_ui(Default::default(), |ui| a.sheets_ui(ui.ctx()));
        out.textures_delta.clear();
    }

    #[test]
    fn script_tab_state_round_trips_and_destructive_scripts_prompt() {
        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        a.nys.open = true;
        a.nys.expanded = true;
        a.nys.error_lines = vec![(1, "script.nys:1: bad call".into())];
        a.nys.pending_fill = Some("nyx.mesh_build()".into());
        a.nys.code = "nyx.project_new(title='X', dim=2)".into();
        let saved = a.nys.tab_state();
        a.nys.apply_tab_state(ScriptTabState::default());
        assert!(!a.nys.open);
        assert!(!a.nys.expanded);
        assert!(a.nys.error_lines.is_empty());
        assert!(a.nys.pending_fill.is_none());
        assert!(a.nys.code.is_empty());
        a.nys.apply_tab_state(saved);
        assert!(a.nys.open);
        assert!(a.nys.expanded);
        assert_eq!(a.nys.error_lines.len(), 1);
        assert_eq!(a.nys.pending_fill.as_deref(), Some("nyx.mesh_build()"));

        a.busy = None;
        a.job = None;
        a.job_kind = None;
        a.nys.confirmed_destructive = true;
        a.request_run_nys_script();
        assert!(!a.nys.confirmed_destructive);
        assert_eq!(
            a.nys.confirm_destructive.as_deref(),
            Some(&["project_new".to_string()][..])
        );
        assert!(!a.nys.running);
        let mut out = ctx.run_ui(Default::default(), |ui| a.nys_confirm_dialog(ui.ctx()));
        out.textures_delta.clear();
    }

    #[test]
    fn unconfirmed_gui_script_refuses_dynamic_destructive_alias() {
        if nyx_script::find_worker().is_none() {
            return;
        }
        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        a.busy = None;
        a.job = None;
        a.job_kind = None;
        a.nys.open = true;
        for dyn_src in [
            "cmd = 'project_' + 'new'\nnyx.call(cmd, dim=2)",
            "fn_alias = nyx.project_new\nfn_alias(dim=2)",
        ] {
            a.nys.code = dyn_src.into();
            a.nys.output = None;
            a.request_run_nys_script();
            assert!(a.nys.confirm_destructive.is_none());
            assert!(!a.nys.confirmed_destructive);
            let t0 = std::time::Instant::now();
            while a.nys.running {
                a.poll();
                let mut out = ctx.run_ui(Default::default(), |ui| a.sheets_ui(ui.ctx()));
                out.textures_delta.clear();
                assert!(t0.elapsed() < std::time::Duration::from_secs(30));
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            let err = a
                .nys
                .output
                .as_ref()
                .expect("output present")
                .as_ref()
                .expect_err("dynamic destructive alias must be refused");
            assert!(
                err.contains("allow_destructive"),
                "{dyn_src}: unexpected error: {err}"
            );
        }
    }

    #[test]
    fn error_lines_lcs_diff_and_highlight_work() {
        let chk = Some(Err("script.nys:3: unknown command `nyx.foo`".to_string()));
        let out = Some(Err(
            "File \"script.nys\", line 7, in <module>\nRuntimeError: boom".to_string(),
        ));
        let parsed = parse_error_lines(&chk, &out);
        assert_eq!(parsed.len(), 2);
        assert_eq!(parsed[0].0, 3);
        assert_eq!(parsed[1].0, 7);

        let diff = lcs_line_diff("a = 1\nb = 2\nc = 3", "a = 1\nb = 99\nc = 3\nd = 4");
        assert_eq!(
            diff,
            vec![
                DiffLine::Same("a = 1".into()),
                DiffLine::Del("b = 2".into()),
                DiffLine::Add("b = 99".into()),
                DiffLine::Same("c = 3".into()),
                DiffLine::Add("d = 4".into()),
            ]
        );

        let ctx = egui::Context::default();
        theme::apply(&ctx);
        let engine = nyx_engine::Engine::new();
        let cmds = nyx_script::highlight::command_names(&engine);
        let src = "# comment\nif True:\n    nyx.mesh_build(h=1e-7, name='a')\n";
        let mut errs = BTreeSet::new();
        errs.insert(2);
        let job =
            nys_highlight_layout(&ctx, src, egui::FontId::monospace(13.0), &errs, Some(&cmds));
        assert_eq!(job.wrap.max_width, f32::INFINITY);
        assert_eq!(job.text, src);
        assert!(!job.sections.is_empty());
        // Error-line background is painted once by the gutter/row post-pass, never inside LayoutJob.
        assert!(job
            .sections
            .iter()
            .all(|s| s.format.background == Color32::TRANSPARENT));
    }

    #[test]
    fn nys_highlight_coalesces_sections_and_distinguishes_modes_and_diagnostics() {
        let ctx = egui::Context::default();
        let engine = nyx_engine::Engine::new();
        let cmds = nyx_script::highlight::command_names(&engine);
        let font = egui::FontId::monospace(13.0);
        let no_errs = BTreeSet::new();

        // Multi-line comment + indentation should coalesce aggressively rather than 1 section per char.
        let cmt_src = "# line one\n# line two\n# line three\n";
        theme::apply_mode(&ctx, false);
        let cmt_job = nys_highlight_layout(&ctx, cmt_src, font.clone(), &no_errs, Some(&cmds));
        assert_eq!(cmt_job.text, cmt_src);
        assert_eq!(
            cmt_job.sections.len(),
            1,
            "contiguous comments and newlines should coalesce to 1 section"
        );
        assert!(cmt_job.sections[0].format.italics);

        // Full script: verify exact byte coverage, coalescing, and Light vs Dark semantic color differences.
        let src = "# λ = 1.55 µm\ndef setup(w):\n    nyx.mesh_build(h=1e-7, name='core')\n    nyx.bogus_cmd()\n";
        theme::apply_mode(&ctx, false);
        let light_job = nys_highlight_layout(&ctx, src, font.clone(), &no_errs, Some(&cmds));
        theme::apply_mode(&ctx, true);
        let dark_job = nys_highlight_layout(&ctx, src, font.clone(), &no_errs, Some(&cmds));

        for job in [&light_job, &dark_job] {
            assert_eq!(job.text, src);
            assert!(
                job.sections.len() < src.len() / 2,
                "sections ({}) should be coalesced well below byte length ({})",
                job.sections.len(),
                src.len()
            );
            let mut cursor = egui::text::ByteIndex(0);
            for sec in &job.sections {
                assert_eq!(sec.byte_range.start, cursor);
                assert!(sec.byte_range.end > sec.byte_range.start);
                assert_eq!(sec.format.background, Color32::TRANSPARENT);
                cursor = sec.byte_range.end;
            }
            assert_eq!(cursor, egui::text::ByteIndex(src.len()));
        }

        let fmt_at = |job: &egui::text::LayoutJob, needle: &str| {
            let start = egui::text::ByteIndex(src.find(needle).expect("needle in src"));
            job.sections
                .iter()
                .find(|s| s.byte_range.start <= start && start < s.byte_range.end)
                .expect("section covering needle")
                .format
                .clone()
        };

        for tok in [
            "# λ",
            "def",
            "setup",
            "nyx",
            "mesh_build",
            "h=",
            "1e-7",
            "'core'",
            "bogus_cmd",
        ] {
            let l = fmt_at(&light_job, tok);
            let d = fmt_at(&dark_job, tok);
            assert_ne!(
                l.color, d.color,
                "token {tok:?} should have distinct Light and Dark colors"
            );
        }
        assert!(
            fmt_at(&dark_job, "h=").italics,
            "keyword arg should be italic"
        );
        assert_ne!(
            fmt_at(&dark_job, "bogus_cmd").underline,
            egui::Stroke::NONE,
            "unknown nyx command should be underlined"
        );
        assert_eq!(
            fmt_at(&dark_job, "mesh_build").underline,
            egui::Stroke::NONE,
            "valid nyx command should not be underlined"
        );

        // Verify live parse diagnostics merge with check/run errors, with check/run taking priority on the same line.
        let parsed = cached_highlight_parse(&ctx, src, Some(&cmds));
        assert!(
            !parsed.diagnostics.is_empty(),
            "unknown nyx.bogus_cmd() should emit a live diagnostic"
        );
        let merged_live = merge_error_lines(src, &[], &parsed.diagnostics);
        assert!(
            merged_live.contains_key(&4),
            "live diagnostic should mark line 4"
        );
        let check_errs = vec![
            (4, "check error wins".to_string()),
            (2, "line 2 check error".to_string()),
        ];
        let merged_prio = merge_error_lines(src, &check_errs, &parsed.diagnostics);
        assert_eq!(
            merged_prio.get(&4).map(String::as_str),
            Some("check error wins")
        );
        assert_eq!(
            merged_prio.get(&2).map(String::as_str),
            Some("line 2 check error")
        );
    }

    #[test]
    fn templates_lookup_and_unique_title_and_version_translation() {
        if let Some(vib) = template_example("08_sapphire_cantilever") {
            assert_eq!(vib.physics, "sms");
            assert_eq!(vib.study, "eigenfrequency");
        }
        assert_eq!(
            unique_workflow_title("Optical waveguide", ["Other"]),
            "Optical waveguide"
        );
        assert_eq!(
            unique_workflow_title("Optical waveguide", ["Optical waveguide"]),
            "Optical waveguide 2"
        );
        assert_eq!(
            unique_workflow_title(
                "Optical waveguide",
                ["Optical waveguide", "Optical waveguide 2"]
            ),
            "Optical waveguide 3"
        );

        let reg = nyx_engine::Engine::new().registry().clone();
        let proj = serde_json::json!({
            "geometry": { "features": [{ "name": "core" }] },
            "physics": [{
                "physics": "dfs",
                "study": { "kind": "heat_transient", "params": { "t_end": 10.0 } },
                "bcs": [{ "kind": "temperature", "on": "xmin", "params": { "T": 300.0 } }],
                "materials": { "plate": "silicon" }
            }],
            "mesh": { "h": 0.05 }
        });
        let changes = vec![
            Change {
                path: "physics.0.study.params.t_end".into(),
                from: Some("5".into()),
                to: Some("10".into()),
            },
            Change {
                path: "mesh.h".into(),
                from: Some("0.1".into()),
                to: Some("0.05".into()),
            },
            Change {
                path: "geometry.features.0.op.Rect.max.0".into(),
                from: Some("1".into()),
                to: Some("2".into()),
            },
            Change {
                path: "physics.0.materials.plate".into(),
                from: Some("air".into()),
                to: Some("silicon".into()),
            },
            Change {
                path: "physics.0.bcs.0.params.T".into(),
                from: Some("293".into()),
                to: Some("300".into()),
            },
            Change {
                path: "title".into(),
                from: Some("A".into()),
                to: Some("B".into()),
            },
        ];
        let grouped = group_version_changes(&changes, &reg, None, Some(&proj));
        assert_eq!(grouped.len(), 5);
        assert_eq!(grouped[0].0, "Geometry");
        assert!(grouped[0].1[0].0.starts_with("core"));
        assert_eq!(grouped[1].0, "Materials");
        assert!(grouped[1].1[0].0.contains("plate"));
        assert_eq!(grouped[2].0, "Conditions");
        assert!(grouped[2].1[0].0.contains("xmin"));
        assert_eq!(grouped[3].0, "Study & Mesh");
        assert_eq!(grouped[3].1[0].0, "End time");
        assert_eq!(grouped[3].1[1].0, "Global element size");
        assert_eq!(grouped[4].0, "General");
        assert_eq!(grouped[4].1[0].0, "Workflow title");
    }

    #[test]
    fn compute_plan_sentence_is_plain_english() {
        let hw = nyx_engine::facade::store::hardware::probe_hardware();
        let env = nyx_engine::facade::store::compute::ComputeEnvOverrides::default();
        for mode in [
            nyx_engine::facade::store::compute::ComputeMode::Interactive,
            nyx_engine::facade::store::compute::ComputeMode::Balanced,
            nyx_engine::facade::store::compute::ComputeMode::Dedicated,
        ] {
            let prefs = nyx_engine::facade::store::compute::ComputePreferences {
                mode,
                ..Default::default()
            };
            let plan =
                nyx_engine::facade::store::compute::derive_compute_plan(&hw, Some(&prefs), &env);
            let s = compute_plan_sentence(&plan);
            assert!(s.starts_with("Currently runs "));
            assert!(!s.contains("bw_knee"));
            assert!(!s.contains("Kingman"));
        }
    }
}
