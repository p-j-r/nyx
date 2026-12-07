// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Third collapsible Sidebar 3 (`StageBay` / `wf_picker`):
//! Hosts searchable catalogs (`AddFeature`, `Material`, `ConditionKind`, `FieldAndColormap`) AND
//! scientific instrument cartridges (`Overview`, `Sweep`, `Guardrails`, `Convergence`, `RunCompare`)
//! in a non-clobbering cartridge stack with live-scrub preview, roving keyboard navigation, and
//! a `< 1100 logical px` slide-over guard for 200% display scaling.

use crate::app::App;
use crate::calm::{self, Guardrail, ModelReadiness};
use crate::colormap::Colormap;
use crate::forms;
use crate::kit;
use crate::shell::OpenWf;
use crate::state::Tab;
use crate::theme;
use crate::wfview::Act;
use eframe::egui::{
    self, Align2, CornerRadius, Id, Key, Margin, Order, Pos2, RichText, Sense, Stroke, TextEdit,
    Vec2,
};
use nyx_engine::facade::geom::model::Op;
use nyx_engine::facade::physics::{BcSpec, MaterialAssign, PropKind};
use serde_json::Value;
use std::collections::BTreeMap;

/// Fixed width of Sidebar 3 (`StageBay`) when docked or floating.
pub const PICKER_WIDTH: f32 = 296.0;
/// Minimum horizontal post-drawer stage space required before docking side-by-side.
pub const PIN_MIN_AVAIL_WIDTH: f32 = 720.0;
/// Window width below which Sidebar 3 slides over Sidebar 2 instead of stacking 3 left columns (1080p @ 200% = 960 px).
pub const SLIDE_OVER_BREAKPOINT: f32 = 1100.0;
/// Minimum protected 3D canvas width at 960 px logical viewport.
#[allow(dead_code)]
pub const MIN_VIEWPORT_WIDTH: f32 = 420.0;

/// True when Sidebar 3 should replace Sidebar 2 in-place (`← Back to Stage`) rather than stacking a 3rd column.
pub fn should_slide_over(window_w: f32) -> bool {
    window_w < SLIDE_OVER_BREAKPOINT
}

/// Computes protected canvas width across responsive layouts.
#[allow(dead_code)]
pub fn effective_canvas_width(
    window_w: f32,
    rail_w: f32,
    inspector_w: f32,
    bay_open: bool,
    bay_w: f32,
) -> f32 {
    if !bay_open {
        (window_w - rail_w - inspector_w).max(0.0)
    } else if should_slide_over(window_w) {
        let slide_w = bay_w.max(inspector_w.min(340.0));
        (window_w - rail_w - slide_w).max(0.0)
    } else {
        (window_w - rail_w - inspector_w - bay_w).max(0.0)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PickerKind {
    AddFeature,
    Material {
        target_region: Option<String>,
        physics_id: String,
        allow_custom: bool,
    },
    ConditionKind {
        physics_id: String,
    },
    FieldAndColormap,
    Overview,
    Sweep,
    Guardrails,
    Convergence,
    RunCompare,
}

impl PickerKind {
    pub fn title(&self) -> String {
        match self {
            Self::AddFeature => "Add Feature".into(),
            Self::Material {
                target_region: Some(r),
                ..
            } => format!("Material · {r}"),
            Self::Material {
                target_region: None,
                ..
            } => "Apply Material (All)".into(),
            Self::ConditionKind { .. } => "Add Condition".into(),
            Self::FieldAndColormap => "Field & Colormap".into(),
            Self::Overview => "Model Overview".into(),
            Self::Sweep => "Parameter Sweep".into(),
            Self::Guardrails => "Physics & Mesh Guardrails".into(),
            Self::Convergence => "Convergence Check (GCI)".into(),
            Self::RunCompare => "Recent Runs & Compare".into(),
        }
    }

    pub fn search_hint(&self) -> &'static str {
        match self {
            Self::AddFeature => "Type to find a feature (↑/↓ select, Enter add)…",
            Self::Material { .. } => "Search materials (↑/↓ live scrub, Enter apply)…",
            Self::ConditionKind { .. } => "Search conditions (↑/↓ select, Enter add)…",
            Self::FieldAndColormap => "Filter fields or colormaps…",
            Self::Overview
            | Self::Sweep
            | Self::Guardrails
            | Self::Convergence
            | Self::RunCompare => "",
        }
    }

    pub fn supports_search(&self) -> bool {
        !self.search_hint().is_empty()
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CartridgeFrame {
    pub kind: PickerKind,
    pub query: String,
    pub selected_idx: usize,
}

/// Persistent stack/pinned/filter/scrub state for Sidebar 3 (`StageBay`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PickerState {
    pub open: Option<PickerKind>,
    pub pinned: bool,
    pub query: String,
    pub focus_search: bool,
    pub selected_idx: usize,
    pub stack: Vec<CartridgeFrame>,
    pub return_focus_id: Option<Id>,
    pub live_scrub: Option<String>,
    opened_frame: Option<u64>,
}

impl PickerState {
    pub fn is_open(&self) -> bool {
        self.open.is_some()
    }

    /// Toggles `kind` off if already active, or pushes onto the non-clobbering cartridge stack.
    pub fn toggle_or_open(&mut self, ctx: &egui::Context, kind: PickerKind) {
        if self.open.as_ref() == Some(&kind) {
            self.close_with_focus(ctx);
        } else {
            self.push_or_open(ctx, kind, ctx.memory(|m| m.focused()));
        }
    }

    /// Opens `kind` on top of the cartridge stack, preserving any open catalog's filter/selection.
    pub fn push_or_open(
        &mut self,
        ctx: &egui::Context,
        kind: PickerKind,
        return_focus: Option<Id>,
    ) {
        if self.open.as_ref() == Some(&kind) {
            return;
        }
        if self.open.is_none() {
            self.return_focus_id = return_focus;
        } else if let Some(prev) = self.open.take() {
            if !self.stack.iter().any(|f| f.kind == prev) {
                self.stack.push(CartridgeFrame {
                    kind: prev,
                    query: std::mem::take(&mut self.query),
                    selected_idx: self.selected_idx,
                });
            }
        }
        self.open = Some(kind);
        self.query.clear();
        self.selected_idx = 0;
        self.live_scrub = None;
        self.focus_search = true;
        self.opened_frame = Some(ctx.cumulative_frame_nr());
    }

    /// Pops the top cartridge back to the previous frame, or closes and restores caller focus.
    pub fn pop_or_close(&mut self, ctx: &egui::Context) -> bool {
        self.live_scrub = None;
        if let Some(prev) = self.stack.pop() {
            self.open = Some(prev.kind);
            self.query = prev.query;
            self.selected_idx = prev.selected_idx;
            self.focus_search = true;
            true
        } else if self.open.is_some() {
            self.close_with_focus(ctx);
            true
        } else {
            false
        }
    }

    pub fn close_with_focus(&mut self, ctx: &egui::Context) {
        let ret = self.return_focus_id.take();
        self.close();
        if let Some(id) = ret {
            ctx.memory_mut(|m| m.request_focus(id));
        }
    }

    pub fn close(&mut self) {
        self.open = None;
        self.stack.clear();
        self.query.clear();
        self.selected_idx = 0;
        self.focus_search = false;
        self.live_scrub = None;
        self.opened_frame = None;
        self.return_focus_id = None;
    }

    pub fn on_picked(&mut self) {
        self.live_scrub = None;
        if !self.pinned {
            if let Some(prev) = self.stack.pop() {
                self.open = Some(prev.kind);
                self.query = prev.query;
                self.selected_idx = prev.selected_idx;
            } else {
                self.close();
            }
        }
    }

    pub fn should_dock(&self, in_main: bool, post_drawer_avail: f32) -> bool {
        self.open.is_some() && self.pinned && in_main && post_drawer_avail >= PIN_MIN_AVAIL_WIDTH
    }
}

/// Optional live workflow context for cartridge rendering (`Overview`, `Sweep`, `Guardrails`, `Convergence`, `RunCompare`).
pub struct BayWfCtx<'a> {
    pub w: &'a mut OpenWf,
    pub acts: &'a mut Vec<Act>,
    pub locked: bool,
    pub readiness: &'a ModelReadiness,
    pub guardrails: &'a [Guardrail],
}

/// Renders Sidebar 3 in slide-over mode (`window_w < 1100 px`) in-place over Sidebar 2 (`← Back to Stage`).
pub fn render_slide_over_in_inspector(
    app: &mut App,
    ui: &mut egui::Ui,
    w_id: &str,
    stage_label: &str,
    wf_ctx: Option<BayWfCtx<'_>>,
) {
    let ctx = ui.ctx().clone();
    render_inner(app, ui, Some(w_id), &ctx, false, Some(stage_label), wf_ctx);
}

/// Renders Sidebar 3 docked side-by-side in `Panel::left` when `should_dock` holds and not in slide-over mode.
pub fn render_docked_panel(
    app: &mut App,
    ui: &mut egui::Ui,
    w_id: Option<&str>,
    in_main: bool,
    post_drawer_avail: f32,
) -> bool {
    render_docked_panel_with_ctx(app, ui, w_id, in_main, post_drawer_avail, None)
}

pub fn render_docked_panel_with_ctx(
    app: &mut App,
    ui: &mut egui::Ui,
    w_id: Option<&str>,
    in_main: bool,
    post_drawer_avail: f32,
    wf_ctx: Option<BayWfCtx<'_>>,
) -> bool {
    let picker = take_picker(app, w_id);
    if should_slide_over(ui.ctx().content_rect().width())
        || !picker.should_dock(in_main, post_drawer_avail)
    {
        put_picker(app, w_id, picker);
        return false;
    }
    let ctx = ui.ctx().clone();
    let salt = w_id.unwrap_or("classic");
    put_picker(app, w_id, picker);

    egui::Panel::left(("wf_picker", salt))
        .exact_size(PICKER_WIDTH)
        .resizable(false)
        .frame(
            egui::Frame::new()
                .fill(theme::card(&ctx))
                .inner_margin(Margin::same(10))
                .stroke(Stroke::new(1.0, theme::line(&ctx))),
        )
        .show(ui, |ui| {
            render_inner(app, ui, w_id, &ctx, true, None, wf_ctx);
        });
    true
}

/// Renders Sidebar 3 as a zero-reflow `296 px` `Order::Foreground` flush rail when unpinned/narrow.
pub fn render_floating_area(
    app: &mut App,
    ctx: &egui::Context,
    w_id: Option<&str>,
    anchor: Pos2,
    in_main: bool,
    post_drawer_avail: f32,
) {
    render_floating_area_with_ctx(app, ctx, w_id, anchor, in_main, post_drawer_avail, None);
}

pub fn render_floating_area_with_ctx(
    app: &mut App,
    ctx: &egui::Context,
    w_id: Option<&str>,
    anchor: Pos2,
    in_main: bool,
    post_drawer_avail: f32,
    wf_ctx: Option<BayWfCtx<'_>>,
) {
    let picker = take_picker(app, w_id);
    if !picker.is_open()
        || should_slide_over(ctx.content_rect().width())
        || picker.should_dock(in_main, post_drawer_avail)
    {
        put_picker(app, w_id, picker);
        return;
    }
    let is_opening_frame = picker.opened_frame == Some(ctx.cumulative_frame_nr());
    let pinned = picker.pinned;
    let can_dock = in_main && post_drawer_avail >= PIN_MIN_AVAIL_WIDTH;
    put_picker(app, w_id, picker);

    let screen = ctx.content_rect();
    let max_x = (screen.right() - PICKER_WIDTH - 8.0).max(8.0);
    let pos = Pos2::new(
        anchor.x.clamp(8.0, max_x),
        anchor.y.clamp(8.0, (screen.bottom() - 240.0).max(8.0)),
    );
    let max_h = (screen.bottom() - pos.y - 8.0).clamp(220.0, 740.0);
    let salt = w_id.unwrap_or("classic");

    let area = egui::Area::new(Id::unique(("wf_picker_area", salt)))
        .order(Order::Foreground)
        .current_pos(pos)
        .sense(Sense::click_and_drag())
        .show(ctx, |ui| {
            ui.set_max_width(PICKER_WIDTH);
            ui.set_max_height(max_h);
            egui::Frame::new()
                .fill(theme::card(ctx))
                .stroke(Stroke::new(1.0, theme::edge(ctx)))
                .corner_radius(CornerRadius::same(12))
                .shadow(theme::shadow_soft(ctx))
                .inner_margin(Margin::same(10))
                .show(ui, |ui| {
                    ui.set_width(PICKER_WIDTH - 20.0);
                    render_inner(app, ui, w_id, ctx, can_dock, None, wf_ctx);
                });
        });

    if !pinned && !is_opening_frame {
        let clicked_outside = ctx.input(|i| {
            i.pointer.primary_pressed()
                && i.pointer
                    .interact_pos()
                    .is_some_and(|p| p.x > anchor.x && !area.response.rect.contains(p))
        });
        if clicked_outside {
            picker_mut(app, w_id).close_with_focus(ctx);
        }
    }
    let _ = Align2::LEFT_TOP;
}

fn picker_mut<'a>(app: &'a mut App, w_id: Option<&str>) -> &'a mut PickerState {
    if let Some(id) = w_id {
        if app.staged_picker.as_ref().is_some_and(|(sid, _)| sid == id) {
            return &mut app.staged_picker.as_mut().unwrap().1;
        }
        if let Some(w) = app.shell.open.get_mut(id) {
            return &mut w.picker;
        }
    }
    &mut app.classic_picker
}

fn take_picker(app: &mut App, w_id: Option<&str>) -> PickerState {
    std::mem::take(picker_mut(app, w_id))
}

fn put_picker(app: &mut App, w_id: Option<&str>, state: PickerState) {
    *picker_mut(app, w_id) = state;
}

fn render_inner(
    app: &mut App,
    ui: &mut egui::Ui,
    w_id: Option<&str>,
    ctx: &egui::Context,
    can_dock: bool,
    slide_over_stage: Option<&str>,
    wf_ctx: Option<BayWfCtx<'_>>,
) {
    let mut picker = take_picker(app, w_id);
    let Some(kind) = picker.open.clone() else {
        put_picker(app, w_id, picker);
        return;
    };

    let mut close = false;
    let mut pop_back = false;
    if let Some(stage_lbl) = slide_over_stage {
        if kit::sub_toggle(ui, true, format!("Back to {stage_lbl}"))
            .on_hover_text("Return to specification panel (Esc)")
            .clicked()
        {
            close = true;
        }
        ui.add_space(4.0);
    } else if let Some(prev) = picker.stack.last() {
        if kit::sub_toggle(ui, false, format!("Back · {}", prev.kind.title()))
            .on_hover_text("Pop top cartridge back to previous tool (Esc)")
            .clicked()
        {
            pop_back = true;
        }
        ui.add_space(4.0);
    }

    ui.horizontal(|ui| {
        let hdr_lbl = ui.label(RichText::new(kind.title()).strong().size(13.5));
        crate::commands::record_landmark_focus(
            ctx,
            crate::commands::Landmark::StageBay,
            hdr_lbl.id,
        );
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let (close_rect, close_resp) =
                ui.allocate_exact_size(Vec2::splat(28.0), Sense::click());
            ui.painter().rect(
                close_rect,
                CornerRadius::same(6),
                if close_resp.hovered() {
                    theme::raised(ctx)
                } else {
                    theme::card(ctx)
                },
                Stroke::new(1.0, theme::edge(ctx)),
                egui::StrokeKind::Inside,
            );
            crate::icons::paint_icon(
                ui,
                close_rect.center(),
                12.0,
                crate::icons::Icon::Close,
                theme::text(ctx),
            );
            if close_resp.has_focus() {
                kit::paint_dual_focus_ring(ui, close_rect, 6.0);
            }
            let close_resp = close_resp.on_hover_text("Close Stage Bay (Esc)");
            close_resp.widget_info(|| {
                egui::WidgetInfo::labeled(egui::Role::Button, true, "Close Stage Bay")
            });
            if close_resp.clicked() {
                close = true;
            }

            if slide_over_stage.is_none() {
                let pin_lbl = if picker.pinned { "Pinned" } else { "Pin" };
                let pin_tip = if can_dock {
                    "Dock side-by-side beside inspector"
                } else {
                    "Docking needs >= 720 px stage width"
                };
                if ui
                    .add_enabled(
                        can_dock || picker.pinned,
                        egui::Button::selectable(picker.pinned, pin_lbl)
                            .min_size(Vec2::new(0.0, 28.0)),
                    )
                    .on_hover_text(pin_tip)
                    .clicked()
                {
                    picker.pinned = !picker.pinned;
                }
            }
        });
    });

    let (nav_up, nav_down, nav_home, nav_enter) = ctx.input(|i| {
        (
            i.key_pressed(Key::ArrowUp),
            i.key_pressed(Key::ArrowDown),
            i.key_pressed(Key::Home),
            i.key_pressed(Key::Enter),
        )
    });

    if kind.supports_search() {
        ui.add_space(4.0);
        let sr = ui.add(
            TextEdit::singleline(&mut picker.query)
                .id(ui.make_persistent_id((
                    "wf_picker_search",
                    w_id.unwrap_or("classic"),
                    kind.search_hint(),
                )))
                .hint_text(kind.search_hint())
                .desired_width(f32::INFINITY),
        );
        crate::commands::record_landmark_focus(ctx, crate::commands::Landmark::StageBay, sr.id);
        if picker.focus_search {
            sr.request_focus();
            picker.focus_search = false;
        }
        if sr.has_focus() && ui.input(|i| i.key_pressed(Key::Escape)) {
            pop_back = true;
        }
        ui.separator();
    } else {
        picker.focus_search = false;
        ui.separator();
    }

    let query = picker.query.trim().to_ascii_lowercase();
    let mut picked = false;
    let mut hovered_scrub: Option<String> = None;

    egui::ScrollArea::vertical()
        .id_salt(("wf_picker_scroll", w_id.unwrap_or("classic"), kind.title()))
        .max_height((ui.available_height() - 28.0).max(140.0))
        .show(ui, |ui| match &kind {
            PickerKind::AddFeature => {
                let has_overlay = app
                    .geom_edit
                    .features
                    .iter()
                    .any(|f| matches!(f.op, Op::Overlay { .. }));
                let mut rows: Vec<(&'static str, &'static str, bool)> = Vec::new();
                for (group, items) in crate::geomui::GROUPS {
                    for &k in items.iter() {
                        if (app.geom_edit.dim == 3 || !crate::geomui::is_3d_kind(k))
                            && !(k == "Overlay" && has_overlay)
                            && crate::geomui::kind_matches_search(k, &query)
                        {
                            let ok = crate::geomui::default_op(
                                k,
                                &app.geom_edit,
                                app.geom_ui.eval_ref(),
                            )
                            .is_some();
                            rows.push((group, k, ok));
                        }
                    }
                }
                if rows.is_empty() {
                    ui.weak("No matching features");
                    return;
                }
                if nav_home {
                    picker.selected_idx = 0;
                } else if nav_up {
                    picker.selected_idx = picker.selected_idx.saturating_sub(1);
                } else if nav_down {
                    picker.selected_idx = (picker.selected_idx + 1).min(rows.len() - 1);
                } else {
                    picker.selected_idx = picker.selected_idx.min(rows.len() - 1);
                }

                let mut last_grp = "";
                for (idx, &(group, fkind, ok)) in rows.iter().enumerate() {
                    if group != last_grp {
                        if !last_grp.is_empty() {
                            ui.add_space(4.0);
                        }
                        ui.label(
                            RichText::new(group)
                                .small()
                                .strong()
                                .color(theme::muted(ctx)),
                        );
                        last_grp = group;
                    }
                    let is_sel = idx == picker.selected_idx;
                    let glyph = crate::geomui::kind_glyph(fkind);
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(glyph).color(if ok {
                            theme::accent(ctx)
                        } else {
                            theme::muted(ctx)
                        }));
                        let resp = ui
                            .add_enabled(ok, egui::Button::selectable(is_sel, fkind))
                            .on_disabled_hover_text(crate::geomui::prerequisite_hint(fkind));
                        if resp.hovered() {
                            hovered_scrub = Some(format!("Feature preview: {fkind}"));
                        }
                        if (resp.clicked() || (is_sel && nav_enter && ok))
                            && crate::geomui::insert_default_feature(
                                &mut app.geom_ui,
                                &mut app.geom_edit,
                                fkind,
                            )
                        {
                            app.geometry_dirty = true;
                            app.migrate_and_prune_materials(&[]);
                            app.edits_changed(ctx);
                            picked = true;
                        }
                    });
                }
            }
            PickerKind::Material {
                target_region,
                physics_id,
                allow_custom,
            } => {
                if *allow_custom {
                    if let Some(reg_key) = target_region {
                        let is_props = app
                            .engine
                            .project()
                            .spec(physics_id)
                            .and_then(|s| s.materials.get(reg_key))
                            .is_some_and(|m| matches!(m, MaterialAssign::Props(_)));
                        if ui.selectable_label(is_props, "Custom values…").clicked() {
                            if let (Some(phys_def), Some(mut spec)) = (
                                app.engine.registry().get(physics_id),
                                app.engine.project().spec(physics_id).cloned(),
                            ) {
                                let map: BTreeMap<String, f64> = phys_def
                                    .properties()
                                    .into_iter()
                                    .filter(|p| p.kind != PropKind::Matrix3x6)
                                    .map(|p| {
                                        (
                                            p.name.clone(),
                                            p.default.unwrap_or_else(|| {
                                                crate::examples::typical(&p.name)
                                            }),
                                        )
                                    })
                                    .collect();
                                spec.materials
                                    .insert(reg_key.clone(), MaterialAssign::Props(map));
                                app.set_problem(physics_id, &spec);
                            }
                            picked = true;
                        }
                        ui.separator();
                    }
                }
                let entries = crate::tabs::build_material_catalog(&app.engine);
                let recent_id = Id::unique("recent_materials");
                let mut recent: Vec<String> =
                    ctx.data(|d| d.get_temp::<Vec<String>>(recent_id).unwrap_or_default());
                let mut chosen: Option<String> = None;

                if query.is_empty() && !recent.is_empty() {
                    ui.label(
                        RichText::new("Recent")
                            .small()
                            .strong()
                            .color(theme::muted(ctx)),
                    );
                    for rname in &recent {
                        if let Some(ent) = entries.iter().find(|e| &e.name == rname) {
                            ui.horizontal(|ui| {
                                let sel_btn = ui
                                    .selectable_label(false, &ent.display_name)
                                    .on_hover_text(&ent.description);
                                let stem = ui.add(
                                    egui::Label::new(
                                        RichText::new(&ent.name).small().color(theme::muted(ctx)),
                                    )
                                    .sense(Sense::click()),
                                );
                                if sel_btn.hovered() || stem.hovered() {
                                    hovered_scrub =
                                        Some(format!("Live scrub: {} ({})", ent.name, ent.preview));
                                }
                                if sel_btn.clicked() || stem.clicked() {
                                    chosen = Some(ent.name.clone());
                                }
                            });
                        }
                    }
                    ui.separator();
                }

                let mut flat = Vec::new();
                for grp in crate::tabs::MAT_GROUPS {
                    for ent in entries.iter().filter(|e| e.group == grp).filter(|e| {
                        query.is_empty()
                            || e.name.to_ascii_lowercase().contains(&query)
                            || e.display_name.to_ascii_lowercase().contains(&query)
                            || e.preview.to_ascii_lowercase().contains(&query)
                            || e.description.to_ascii_lowercase().contains(&query)
                    }) {
                        flat.push((grp, ent));
                    }
                }
                if flat.is_empty() {
                    ui.weak("No matching materials");
                } else {
                    if nav_home {
                        picker.selected_idx = 0;
                    } else if nav_up {
                        picker.selected_idx = picker.selected_idx.saturating_sub(1);
                    } else if nav_down {
                        picker.selected_idx = (picker.selected_idx + 1).min(flat.len() - 1);
                    } else {
                        picker.selected_idx = picker.selected_idx.min(flat.len() - 1);
                    }
                    if nav_up || nav_down || nav_home {
                        let ent = flat[picker.selected_idx].1;
                        hovered_scrub = Some(format!("Live scrub: {} ({})", ent.name, ent.preview));
                    }

                    let mut last_grp = "";
                    for (idx, &(grp, ent)) in flat.iter().enumerate() {
                        if grp != last_grp {
                            if !last_grp.is_empty() {
                                ui.add_space(4.0);
                            }
                            ui.label(RichText::new(grp).small().strong().color(theme::muted(ctx)));
                            last_grp = grp;
                        }
                        let is_sel = idx == picker.selected_idx;
                        let row_r = ui.horizontal_wrapped(|ui| {
                            let b = ui.selectable_label(is_sel, &ent.display_name);
                            let stem = ui.add(
                                egui::Label::new(
                                    RichText::new(&ent.name).small().color(theme::muted(ctx)),
                                )
                                .sense(Sense::click()),
                            );
                            if b.clicked() || stem.clicked() || (is_sel && nav_enter) {
                                chosen = Some(ent.name.clone());
                            }
                            if !ent.preview.is_empty() {
                                ui.label(
                                    RichText::new(&ent.preview).small().color(theme::muted(ctx)),
                                );
                            }
                            b.hovered() || stem.hovered()
                        });
                        if row_r.inner || row_r.response.hovered() {
                            hovered_scrub =
                                Some(format!("Live scrub: {} ({})", ent.name, ent.preview));
                        }
                        if !ent.description.is_empty() {
                            row_r.response.on_hover_text(&ent.description);
                        }
                    }
                }
                if let Some(mat_name) = chosen {
                    recent.retain(|x| x != &mat_name);
                    recent.insert(0, mat_name.clone());
                    recent.truncate(5);
                    ctx.data_mut(|d| d.insert_temp(recent_id, recent));
                    if let Some(mut spec) = app.engine.project().spec(physics_id).cloned() {
                        match target_region {
                            Some(reg) => {
                                let key =
                                    crate::tabs::resolve_material_key(&app.material_regions(), reg);
                                spec.materials.insert(key, MaterialAssign::Named(mat_name));
                            }
                            None => {
                                for (_, key) in app.material_regions() {
                                    spec.materials
                                        .insert(key, MaterialAssign::Named(mat_name.clone()));
                                }
                            }
                        }
                        app.set_problem(physics_id, &spec);
                    }
                    picked = true;
                }
            }
            PickerKind::ConditionKind { physics_id } => {
                let dim = app.doc.dim();
                let kinds = app
                    .engine
                    .registry()
                    .get(physics_id)
                    .map(|p| p.bc_kinds())
                    .unwrap_or_default();
                let spec_opt = app.engine.project().spec(physics_id).cloned();
                if let Some(mut spec) = spec_opt {
                    let matching: Vec<_> = kinds
                        .iter()
                        .filter(|k| {
                            query.is_empty()
                                || k.name.to_ascii_lowercase().contains(&query)
                                || k.kind.to_ascii_lowercase().contains(&query)
                        })
                        .collect();
                    if matching.is_empty() {
                        ui.weak("No matching conditions");
                    } else {
                        if nav_home {
                            picker.selected_idx = 0;
                        } else if nav_up {
                            picker.selected_idx = picker.selected_idx.saturating_sub(1);
                        } else if nav_down {
                            picker.selected_idx = (picker.selected_idx + 1).min(matching.len() - 1);
                        } else {
                            picker.selected_idx = picker.selected_idx.min(matching.len() - 1);
                        }
                        for (idx, k) in matching.iter().enumerate() {
                            let reason = crate::tabs::bc_compatibility_reason(
                                physics_id,
                                &spec.study.kind,
                                dim,
                                &k.kind,
                            );
                            let lbl = match reason {
                                Some(why) => format!("{} ({why})", k.name),
                                None => k.name.clone(),
                            };
                            let is_sel = idx == picker.selected_idx;
                            let resp = ui.add_enabled(
                                reason.is_none(),
                                egui::Button::selectable(is_sel, lbl),
                            );
                            if let Some(why) = reason {
                                resp.on_disabled_hover_text(why);
                            } else if resp.clicked() || (is_sel && nav_enter) {
                                let mut params = Value::Null;
                                forms::fill_required(&k.params, &mut params);
                                spec.bcs.push(BcSpec {
                                    on: String::new(),
                                    kind: k.kind.clone(),
                                    params,
                                });
                                app.set_problem(physics_id, &spec);
                                app.rules_dirty = true;
                                picked = true;
                                break;
                            }
                        }
                    }
                }
            }
            PickerKind::FieldAndColormap => {
                if let Some(cur) = app.current {
                    if let Some(rv) = app.results.get_mut(cur) {
                        let sol = rv.sol.min(rv.sols.len().saturating_sub(1));
                        if let Some(s) = rv.sols.get(sol) {
                            ui.label(
                                RichText::new("Fields")
                                    .small()
                                    .strong()
                                    .color(theme::muted(ctx)),
                            );
                            for (idx, f) in s.fields.iter().enumerate() {
                                if !query.is_empty()
                                    && !f.name.to_ascii_lowercase().contains(&query)
                                {
                                    continue;
                                }
                                let lbl = if f.unit.is_empty() {
                                    f.name.clone()
                                } else {
                                    format!("{} [{}]", f.name, f.unit)
                                };
                                let resp = ui.selectable_label(rv.field == idx, &lbl);
                                if resp.hovered() {
                                    hovered_scrub = Some(format!("Field preview: {lbl}"));
                                }
                                if resp.clicked() {
                                    rv.field = idx;
                                    rv.values_cache = None;
                                    picked = true;
                                }
                            }
                            ui.add_space(6.0);
                            ui.separator();
                        }
                    }
                }
                ui.label(
                    RichText::new("Colormaps")
                        .small()
                        .strong()
                        .color(theme::muted(ctx)),
                );
                for cm in Colormap::ALL {
                    if !query.is_empty() && !cm.name().to_ascii_lowercase().contains(&query) {
                        continue;
                    }
                    ui.horizontal(|ui| {
                        let (swatch_rect, _) =
                            ui.allocate_exact_size(Vec2::new(68.0, 12.0), Sense::hover());
                        let steps = 16usize;
                        let step_w = swatch_rect.width() / steps as f32;
                        for i in 0..steps {
                            let t = (i as f32 + 0.5) / steps as f32;
                            let seg = egui::Rect::from_min_size(
                                Pos2::new(
                                    swatch_rect.left() + i as f32 * step_w,
                                    swatch_rect.top(),
                                ),
                                Vec2::new(step_w + 0.5, swatch_rect.height()),
                            );
                            ui.painter().rect_filled(seg, 0.0, cm.sample(t));
                        }
                        ui.painter().rect_stroke(
                            swatch_rect,
                            2.0,
                            Stroke::new(1.0, theme::line(ctx)),
                            egui::StrokeKind::Inside,
                        );
                        let resp = ui.selectable_label(app.colormap == cm, cm.name());
                        if resp.hovered() {
                            hovered_scrub = Some(format!("Colormap scrub: {}", cm.name()));
                        }
                        if resp.clicked() {
                            app.colormap = cm;
                            picked = true;
                        }
                    });
                }
            }
            PickerKind::Overview => {
                if let Some(wf) = wf_ctx {
                    let readiness = wf.readiness;
                    let pct_col = if readiness.percent >= 85 {
                        theme::success(ctx)
                    } else if readiness.percent >= 50 {
                        theme::activity_text(ctx)
                    } else {
                        theme::danger(ctx)
                    };
                    ui.horizontal(|ui| {
                        kit::badge(
                            ui,
                            theme::raised(ctx),
                            pct_col,
                            format!("{}% ready", readiness.percent),
                        );
                    });
                    ui.add_space(6.0);
                    let mut open_guardrails = false;
                    let mut jump_tab: Option<Tab> = None;
                    let mut dummy_close = false;
                    calm::render_overview_body(
                        ui,
                        readiness,
                        app.error.is_none() && wf.w.load_error.is_none(),
                        &mut open_guardrails,
                        &mut jump_tab,
                        &mut dummy_close,
                        false,
                    );
                    if let Some(tab) = jump_tab {
                        wf.w.tab = tab;
                        wf.w.drawer_open = true;
                        wf.w.drawer_tucked = false;
                        wf.acts.push(Act::Tab(tab));
                    }
                    if open_guardrails {
                        picker.push_or_open(ctx, PickerKind::Guardrails, None);
                    }
                }
            }
            PickerKind::Sweep => {
                if let Some(wf) = wf_ctx {
                    let w = wf.w;
                    let acts = wf.acts;
                    ui.add_enabled_ui(!wf.locked, |ui| {
                        app.sweep_section(ui, w, acts);
                    });
                }
            }
            PickerKind::Guardrails => {
                if let Some(wf) = wf_ctx {
                    if let Some(fix) = calm::render_guardrails_body(ui, wf.guardrails, wf.locked) {
                        calm::apply_guardrail_fix(app, wf.w, fix);
                    }
                }
            }
            PickerKind::Convergence => {
                let locked = wf_ctx.as_ref().is_some_and(|wf| wf.locked);
                if calm::render_convergence_body(ui, app, locked) {
                    app.check_convergence();
                }
            }
            PickerKind::RunCompare => {
                if let Some(wf) = wf_ctx {
                    if calm::render_run_compare_body(ui, app, &wf.w.runs, wf.acts) {
                        close = true;
                    }
                }
            }
        });

    if let Some(scrub) = hovered_scrub {
        picker.live_scrub = Some(scrub);
    }
    if let Some(ref scrub_msg) = picker.live_scrub {
        ui.separator();
        ui.label(
            RichText::new(scrub_msg)
                .size(11.0)
                .color(theme::accent(ctx)),
        );
    }

    if close {
        picker.close_with_focus(ctx);
    } else if pop_back {
        picker.pop_or_close(ctx);
    } else if picked {
        picker.on_picked();
    }
    put_picker(app, w_id, picker);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn picker_dock_threshold_and_auto_collapse_behave_correctly() {
        let ctx = egui::Context::default();
        let mut st = PickerState::default();
        assert!(!st.is_open());
        st.toggle_or_open(&ctx, PickerKind::AddFeature);
        assert!(st.is_open());
        assert!(!st.should_dock(true, 1000.0));
        st.pinned = true;
        assert!(st.should_dock(true, 720.0));
        assert!(!st.should_dock(true, 719.0));
        assert!(!st.should_dock(false, 900.0));

        st.pinned = false;
        st.on_picked();
        assert!(!st.is_open(), "unpinned picker auto-collapses on pick");
    }

    #[test]
    fn cartridge_stack_preserves_filter_and_200pct_slide_over_protects_canvas() {
        let ctx = egui::Context::default();
        let mut st = PickerState::default();
        let origin = Id::unique("mat_trigger");
        st.push_or_open(
            &ctx,
            PickerKind::Material {
                target_region: Some("core".into()),
                physics_id: "ems".into(),
                allow_custom: true,
            },
            Some(origin),
        );
        st.query = "silicon".into();
        st.selected_idx = 2;

        // Pushing Guardrails onto the stack preserves Material query + index
        st.push_or_open(&ctx, PickerKind::Guardrails, None);
        assert_eq!(st.open, Some(PickerKind::Guardrails));
        assert_eq!(st.stack.len(), 1);
        assert_eq!(st.query, "");

        assert!(st.pop_or_close(&ctx));
        assert!(matches!(st.open, Some(PickerKind::Material { .. })));
        assert_eq!(st.query, "silicon");
        assert_eq!(st.selected_idx, 2);

        // Popping last cartridge closes bay and restores focus to origin
        assert!(st.pop_or_close(&ctx));
        assert!(!st.is_open());
        assert_eq!(ctx.memory(|m| m.focused()), Some(origin));

        // 1920x1080 @ 200% = 960 logical px -> triggers slide-over & protects >= 420 px canvas
        assert!(should_slide_over(960.0));
        assert!(!should_slide_over(1280.0));
        assert!(
            effective_canvas_width(960.0, 60.0, 340.0, true, PICKER_WIDTH) >= MIN_VIEWPORT_WIDTH
        );
    }
}
