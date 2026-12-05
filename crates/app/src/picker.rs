// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Third collapsible selection sidebar (`wf_picker`): replaces nested popup dropdowns
//! for `+ add feature`, `Materials`, `+ add condition`, and `Field & Colormap` with a
//! searchable, zero-reflow (or optionally dockable above `720 px`) catalog rail.

use crate::app::App;
use crate::colormap::Colormap;
use crate::forms;
use crate::theme;
use eframe::egui::{
    self, Align2, CornerRadius, Id, Key, Margin, Order, Pos2, RichText, Sense, Stroke, TextEdit,
    Vec2,
};
use nyx_engine::facade::geom::model::Op;
use nyx_engine::facade::physics::{BcSpec, MaterialAssign, PropKind};
use serde_json::Value;
use std::collections::BTreeMap;

/// Fixed width of the third selection rail (both floating and docked).
pub const PICKER_WIDTH: f32 = 296.0;
/// Minimum horizontal post-drawer stage space required before docking into `Panel::left`.
pub const PIN_MIN_AVAIL_WIDTH: f32 = 720.0;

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
        }
    }

    pub fn search_hint(&self) -> &'static str {
        match self {
            Self::AddFeature => "Type to find a feature…",
            Self::Material { .. } => "Search materials…",
            Self::ConditionKind { .. } => "Search conditions…",
            Self::FieldAndColormap => "Filter fields or colormaps…",
        }
    }
}

/// Persistent open/pinned/filter state for the third collapsible selection sidebar.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PickerState {
    pub open: Option<PickerKind>,
    pub pinned: bool,
    pub query: String,
    pub focus_search: bool,
    opened_frame: Option<u64>,
}

impl PickerState {
    pub fn is_open(&self) -> bool {
        self.open.is_some()
    }

    pub fn toggle_or_open(&mut self, ctx: &egui::Context, kind: PickerKind) {
        if self.open.as_ref() == Some(&kind) {
            self.close();
        } else {
            self.open = Some(kind);
            self.query.clear();
            self.focus_search = true;
            self.opened_frame = Some(ctx.cumulative_frame_nr());
        }
    }

    pub fn close(&mut self) {
        self.open = None;
        self.query.clear();
        self.focus_search = false;
        self.opened_frame = None;
    }

    pub fn on_picked(&mut self) {
        if !self.pinned {
            self.close();
        }
    }

    pub fn should_dock(&self, in_main: bool, post_drawer_avail: f32) -> bool {
        self.open.is_some() && self.pinned && in_main && post_drawer_avail >= PIN_MIN_AVAIL_WIDTH
    }
}

/// Renders the third selection sidebar docked in `Panel::left` when `should_dock` holds.
pub fn render_docked_panel(
    app: &mut App,
    ui: &mut egui::Ui,
    w_id: Option<&str>,
    in_main: bool,
    post_drawer_avail: f32,
) -> bool {
    let picker = take_picker(app, w_id);
    if !picker.should_dock(in_main, post_drawer_avail) {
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
            render_inner(app, ui, w_id, &ctx, true);
        });
    true
}

/// Renders the third selection sidebar as a zero-reflow `296 px` `Order::Foreground` flush rail.
pub fn render_floating_area(
    app: &mut App,
    ctx: &egui::Context,
    w_id: Option<&str>,
    anchor: Pos2,
    in_main: bool,
    post_drawer_avail: f32,
) {
    let picker = take_picker(app, w_id);
    if !picker.is_open() || picker.should_dock(in_main, post_drawer_avail) {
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
    let max_h = (screen.bottom() - pos.y - 8.0).clamp(220.0, 680.0);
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
                    render_inner(app, ui, w_id, ctx, can_dock);
                });
        });

    if !pinned && !is_opening_frame {
        let clicked_outside = ctx.input(|i| {
            i.pointer.primary_pressed()
                && i.pointer
                    .interact_pos()
                    .is_some_and(|p| !area.response.rect.contains(p))
        });
        if clicked_outside {
            picker_mut(app, w_id).close();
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
) {
    let mut picker = take_picker(app, w_id);
    let Some(kind) = picker.open.clone() else {
        put_picker(app, w_id, picker);
        return;
    };

    let mut close = false;
    ui.horizontal(|ui| {
        ui.label(RichText::new(kind.title()).strong().size(13.5));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui
                .small_button("×")
                .on_hover_text("Close picker (Esc)")
                .clicked()
            {
                close = true;
            }
            let pin_lbl = if picker.pinned { "Pinned" } else { "Pin" };
            let pin_tip = if can_dock {
                "Dock side-by-side beside inspector"
            } else {
                "Docking needs >= 720 px stage width"
            };
            if ui
                .add_enabled(
                    can_dock || picker.pinned,
                    egui::Button::selectable(picker.pinned, pin_lbl),
                )
                .on_hover_text(pin_tip)
                .clicked()
            {
                picker.pinned = !picker.pinned;
            }
        });
    });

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
    if picker.focus_search {
        sr.request_focus();
        picker.focus_search = false;
    }
    if sr.has_focus() && ui.input(|i| i.key_pressed(Key::Escape)) {
        close = true;
    }
    ui.separator();

    let query = picker.query.trim().to_ascii_lowercase();
    let mut picked = false;
    egui::ScrollArea::vertical()
        .id_salt(("wf_picker_scroll", w_id.unwrap_or("classic"), kind.title()))
        .max_height((ui.available_height() - 6.0).max(140.0))
        .show(ui, |ui| match &kind {
            PickerKind::AddFeature => {
                let has_overlay = app
                    .geom_edit
                    .features
                    .iter()
                    .any(|f| matches!(f.op, Op::Overlay { .. }));
                let mut any = false;
                for (group, items) in crate::geomui::GROUPS {
                    let matching: Vec<&str> = items
                        .iter()
                        .copied()
                        .filter(|k| app.geom_edit.dim == 3 || !crate::geomui::is_3d_kind(k))
                        .filter(|k| !(*k == "Overlay" && has_overlay))
                        .filter(|k| crate::geomui::kind_matches_search(k, &query))
                        .collect();
                    if matching.is_empty() {
                        continue;
                    }
                    any = true;
                    ui.label(
                        RichText::new(group)
                            .small()
                            .strong()
                            .color(theme::muted(ctx)),
                    );
                    for fkind in matching {
                        let ok = crate::geomui::default_op(
                            fkind,
                            &app.geom_edit,
                            app.geom_ui.eval_ref(),
                        )
                        .is_some();
                        let glyph = crate::geomui::kind_glyph(fkind);
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(glyph).color(if ok {
                                theme::accent(ctx)
                            } else {
                                theme::muted(ctx)
                            }));
                            let resp = ui
                                .add_enabled(ok, egui::Button::selectable(false, fkind))
                                .on_disabled_hover_text(crate::geomui::prerequisite_hint(fkind));
                            if resp.clicked()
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
                    ui.add_space(4.0);
                }
                if !any {
                    ui.weak("No matching features");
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
                                if ui
                                    .selectable_label(false, &ent.display_name)
                                    .on_hover_text(&ent.description)
                                    .clicked()
                                {
                                    chosen = Some(ent.name.clone());
                                }
                                if ui
                                    .add(
                                        egui::Label::new(
                                            RichText::new(&ent.name)
                                                .small()
                                                .color(theme::muted(ctx)),
                                        )
                                        .sense(Sense::click()),
                                    )
                                    .clicked()
                                {
                                    chosen = Some(ent.name.clone());
                                }
                            });
                        }
                    }
                    ui.separator();
                }

                let mut any = false;
                for grp in crate::tabs::MAT_GROUPS {
                    let matching: Vec<_> = entries
                        .iter()
                        .filter(|e| e.group == grp)
                        .filter(|e| {
                            query.is_empty()
                                || e.name.to_ascii_lowercase().contains(&query)
                                || e.display_name.to_ascii_lowercase().contains(&query)
                                || e.preview.to_ascii_lowercase().contains(&query)
                                || e.description.to_ascii_lowercase().contains(&query)
                        })
                        .collect();
                    if matching.is_empty() {
                        continue;
                    }
                    any = true;
                    ui.label(RichText::new(grp).small().strong().color(theme::muted(ctx)));
                    for ent in matching {
                        let row_r = ui.horizontal_wrapped(|ui| {
                            let b = ui.selectable_label(false, &ent.display_name);
                            let stem = ui.add(
                                egui::Label::new(
                                    RichText::new(&ent.name).small().color(theme::muted(ctx)),
                                )
                                .sense(Sense::click()),
                            );
                            if b.clicked() || stem.clicked() {
                                chosen = Some(ent.name.clone());
                            }
                            if !ent.preview.is_empty() {
                                ui.label(
                                    RichText::new(&ent.preview).small().color(theme::muted(ctx)),
                                );
                            }
                        });
                        if !ent.description.is_empty() {
                            row_r.response.on_hover_text(&ent.description);
                        }
                    }
                    ui.add_space(4.0);
                }
                if !any {
                    ui.weak("No matching materials");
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
                    let mut any = false;
                    for k in &kinds {
                        if !query.is_empty()
                            && !k.name.to_ascii_lowercase().contains(&query)
                            && !k.kind.to_ascii_lowercase().contains(&query)
                        {
                            continue;
                        }
                        any = true;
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
                        let resp =
                            ui.add_enabled(reason.is_none(), egui::Button::selectable(false, lbl));
                        if let Some(why) = reason {
                            resp.on_disabled_hover_text(why);
                        } else if resp.clicked() {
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
                        }
                    }
                    if !any {
                        ui.weak("No matching conditions");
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
                                if ui.selectable_label(rv.field == idx, lbl).clicked() {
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
                        if ui.selectable_label(app.colormap == cm, cm.name()).clicked() {
                            app.colormap = cm;
                            picked = true;
                        }
                    });
                }
            }
        });

    if close {
        picker.close();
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
}
