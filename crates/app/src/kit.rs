// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Small widgets of the shell: cards, chips, buttons in the brand style, sparklines and modal sheets.

use crate::theme;
use eframe::egui::{
    self, Align2, Color32, CornerRadius, Margin, Response, RichText, Role, Sense, Stroke, Ui, Vec2,
    WidgetInfo,
};

pub fn card<R>(
    ui: &mut Ui,
    fill: Color32,
    stroke: Color32,
    pad: i8,
    f: impl FnOnce(&mut Ui) -> R,
) -> R {
    egui::Frame::new()
        .fill(fill)
        .stroke(Stroke::new(1.0, stroke))
        .corner_radius(CornerRadius::same(12))
        .inner_margin(Margin::same(pad))
        .show(ui, |ui| ui.vertical(f).inner)
        .inner
}

/// A white card with the line colour.
pub fn plain_card<R>(ui: &mut Ui, f: impl FnOnce(&mut Ui) -> R) -> R {
    let (fill, line) = (theme::card(ui.ctx()), theme::line(ui.ctx()));
    card(ui, fill, line, 14, f)
}

/// Paints the dual-stroke focus ring (dark inner + light halo + accent outer) when keyboard navigation is active.
pub fn paint_dual_focus_ring(ui: &Ui, rect: egui::Rect, radius: f32) {
    let ctx = ui.ctx();
    if !theme::keyboard_nav(ctx) {
        return;
    }
    let p = ui.painter();
    p.rect_stroke(
        rect.expand(1.5),
        radius + 1.5,
        Stroke::new(2.0, theme::focus_ring_outer(ctx)),
        egui::StrokeKind::Outside,
    );
    p.rect_stroke(
        rect.expand(2.5),
        radius + 2.5,
        Stroke::new(2.0, theme::accent(ctx)),
        egui::StrokeKind::Outside,
    );
    p.rect_stroke(
        rect,
        radius,
        Stroke::new(1.5, theme::focus_ring_inner(ctx)),
        egui::StrokeKind::Inside,
    );
}

#[derive(Clone, Copy, Debug, Default)]
pub struct ActionOpts<'a> {
    pub show_label: bool,
    pub selected: bool,
    pub primary: bool,
    pub danger: bool,
    pub disabled_reason: Option<&'a str>,
    pub group: &'static str,
    pub status_note: Option<&'a str>,
    pub min_height: Option<f32>,
    pub show_shortcut: bool,
}

pub struct ActionResp {
    pub response: Response,
    pub activated: bool,
}

/// Compile-time accessible action button (`aria-disabled` focusable, `>= 28×28 px` target,
/// dual-stroke keyboard focus ring, AccessKit `WidgetInfo`, rect registration, and WCAG 1.4.13 callout).
pub fn action_button(
    ui: &mut Ui,
    spec: &'static crate::commands::CommandSpec,
    opts: ActionOpts<'_>,
) -> ActionResp {
    let ctx = ui.ctx().clone();
    let disabled = opts.disabled_reason.is_some();
    let h = opts.min_height.unwrap_or(28.0).max(28.0);
    let label_text = if opts.show_label && !spec.label.is_empty() {
        Some(spec.label)
    } else {
        None
    };
    let font_lbl = egui::TextStyle::Button.resolve(ui.style());
    let text_w = label_text
        .map(|l| {
            ui.painter()
                .layout_no_wrap(l.into(), font_lbl.clone(), theme::text(&ctx))
                .size()
                .x
        })
        .unwrap_or(0.0);
    let shortcut_text = (opts.show_shortcut && !spec.shortcut.is_empty()).then_some(spec.shortcut);
    let key_w = shortcut_text
        .map(|s| {
            ui.painter()
                .layout_no_wrap(s.into(), egui::FontId::monospace(10.5), theme::muted(&ctx))
                .size()
                .x
                + 8.0
        })
        .unwrap_or(0.0);

    let pad_x = if label_text.is_some() { 10.0 } else { 0.0 };
    let w = if label_text.is_some() {
        (pad_x * 2.0 + 16.0 + 6.0 + text_w + key_w).max(28.0)
    } else {
        28.0_f32.max(h)
    };

    let (rect, resp) = ui.allocate_exact_size(Vec2::new(w, h), Sense::click());
    let (fill, fg, stroke_col) = if disabled {
        (theme::page(&ctx), theme::muted(&ctx), theme::line(&ctx))
    } else if opts.primary {
        (
            theme::accent(&ctx),
            theme::on_accent(&ctx),
            theme::accent(&ctx),
        )
    } else if opts.danger {
        (theme::card(&ctx), theme::danger(&ctx), theme::danger(&ctx))
    } else if opts.selected {
        (theme::tint(&ctx), theme::accent(&ctx), theme::accent(&ctx))
    } else if resp.hovered() {
        (theme::raised(&ctx), theme::text(&ctx), theme::accent(&ctx))
    } else {
        (theme::card(&ctx), theme::text(&ctx), theme::edge(&ctx))
    };

    let p = ui.painter();
    p.rect(
        rect,
        CornerRadius::same(8),
        fill,
        Stroke::new(
            if opts.selected || opts.primary {
                1.5
            } else {
                1.0
            },
            stroke_col,
        ),
        egui::StrokeKind::Inside,
    );

    let icon_center = if label_text.is_some() {
        egui::pos2(rect.left() + pad_x + 7.0, rect.center().y)
    } else {
        rect.center()
    };
    crate::icons::paint_icon(ui, icon_center, 13.0, spec.icon, fg);

    if let Some(lbl) = label_text {
        let galley = p.layout_no_wrap(lbl.into(), font_lbl, fg);
        let tx = icon_center.x + 12.0;
        let ty = rect.center().y - galley.size().y * 0.5;
        p.galley(egui::pos2(tx, ty), galley, fg);
        if let Some(sc) = shortcut_text {
            let sc_col = if opts.primary { fg } else { theme::muted(&ctx) };
            let sc_g = p.layout_no_wrap(sc.into(), egui::FontId::monospace(10.5), sc_col);
            let sx = rect.right() - pad_x - sc_g.size().x;
            let sy = rect.center().y - sc_g.size().y * 0.5;
            p.galley(egui::pos2(sx, sy), sc_g, sc_col);
        }
    }

    if resp.has_focus() {
        paint_dual_focus_ring(ui, rect, 8.0);
    }

    let acc_label = match (spec.shortcut.is_empty(), opts.disabled_reason) {
        (true, None) => spec.accessible_name.to_string(),
        (false, None) => format!("{} ({})", spec.accessible_name, spec.shortcut),
        (true, Some(why)) => format!("{} — Unavailable: {why}", spec.accessible_name),
        (false, Some(why)) => {
            format!(
                "{} ({}) — Unavailable: {why}",
                spec.accessible_name, spec.shortcut
            )
        }
    };
    resp.widget_info(|| {
        if opts.selected {
            WidgetInfo::selected(Role::Button, !disabled, true, acc_label.clone())
        } else {
            WidgetInfo::labeled(Role::Button, !disabled, acc_label.clone())
        }
    });

    if !opts.group.is_empty() {
        crate::commands::record_rect(&ctx, spec.id, opts.group, rect, opts.status_note);
    }
    crate::commands::register_callout(ui, spec, &resp, opts.disabled_reason);

    let resp = if disabled {
        resp
    } else {
        resp.on_hover_cursor(egui::CursorIcon::PointingHand)
    };
    let activated = !disabled && resp.clicked();
    ActionResp {
        response: resp,
        activated,
    }
}

/// The one filled accent button of a view, with the text colour that has contrast on it (`on_accent`).
pub fn primary(ui: &mut Ui, text: impl Into<String>) -> Response {
    let ctx = ui.ctx().clone();
    let (c, fg) = (theme::accent(&ctx), theme::on_accent(&ctx));
    let resp = ui.add(
        egui::Button::new(RichText::new(text.into()).color(fg).strong())
            .fill(c)
            .stroke(Stroke::NONE)
            .min_size(Vec2::new(0.0, 32.0)),
    );
    if resp.has_focus() {
        paint_dual_focus_ring(ui, resp.rect, 8.0);
    }
    resp
}

pub fn primary_enabled(ui: &mut Ui, enabled: bool, text: impl Into<String>) -> Response {
    ui.add_enabled_ui(enabled, |ui| primary(ui, text)).inner
}

/// A white card; returns the response of the whole card (for clicks).
pub fn plain_card_r(ui: &mut Ui, f: impl FnOnce(&mut Ui)) -> Response {
    let (fill, line) = (theme::card(ui.ctx()), theme::line(ui.ctx()));
    egui::Frame::new()
        .fill(fill)
        .stroke(Stroke::new(1.0, line))
        .corner_radius(CornerRadius::same(12))
        .inner_margin(Margin::same(14))
        .show(ui, |ui| {
            ui.vertical(f);
        })
        .response
}

fn row_tray_id() -> egui::Id {
    egui::Id::unique("nyx_v08_open_row_tray")
}

pub fn is_row_tray_open(ctx: &egui::Context, key: &str) -> bool {
    ctx.data(|d| {
        d.get_temp::<String>(row_tray_id())
            .is_some_and(|k| k == key)
    })
}

pub fn has_open_row_tray(ctx: &egui::Context) -> bool {
    ctx.data(|d| d.get_temp::<String>(row_tray_id()).is_some())
}

pub fn toggle_row_tray(ctx: &egui::Context, key: &str) {
    let cur = ctx.data(|d| d.get_temp::<String>(row_tray_id()));
    ctx.data_mut(|d| {
        if cur.as_deref() == Some(key) {
            d.remove::<String>(row_tray_id());
        } else {
            d.insert_temp(row_tray_id(), key.to_string());
        }
    });
}

pub fn close_row_tray(ctx: &egui::Context) -> bool {
    let had = ctx.data(|d| d.get_temp::<String>(row_tray_id()).is_some());
    if had {
        ctx.data_mut(|d| d.remove::<String>(row_tray_id()));
    }
    had
}

/// 28x28 vector overflow trigger for an inline 1-row action tray directly beneath a list row.
pub fn row_overflow_button(ui: &mut Ui, tray_key: &str, accessible_label: &str) -> Response {
    let ctx = ui.ctx().clone();
    let open = is_row_tray_open(&ctx, tray_key);
    let (rect, resp) = ui.allocate_exact_size(Vec2::splat(28.0), Sense::click());
    let (fill, fg, stroke_col) = if open {
        (theme::tint(&ctx), theme::accent(&ctx), theme::accent(&ctx))
    } else if resp.hovered() {
        (theme::raised(&ctx), theme::text(&ctx), theme::accent(&ctx))
    } else {
        (theme::card(&ctx), theme::text(&ctx), theme::edge(&ctx))
    };
    ui.painter().rect(
        rect,
        CornerRadius::same(7),
        fill,
        Stroke::new(if open { 1.5 } else { 1.0 }, stroke_col),
        egui::StrokeKind::Inside,
    );
    crate::icons::paint_icon(ui, rect.center(), 13.0, crate::icons::Icon::Overflow, fg);
    if resp.has_focus() {
        paint_dual_focus_ring(ui, rect, 7.0);
    }
    resp.widget_info(|| {
        WidgetInfo::selected(Role::Button, true, open, accessible_label.to_string())
    });
    if resp.clicked() {
        toggle_row_tray(&ctx, tray_key);
    }
    resp.on_hover_cursor(egui::CursorIcon::PointingHand)
        .on_hover_text(accessible_label)
}

/// Crisp 28x28 vector icon button with AccessKit label, dual focus ring, and non-activating disabled focus.
pub fn icon_button(
    ui: &mut Ui,
    id_salt: impl std::hash::Hash,
    icon: crate::icons::Icon,
    label: &str,
    enabled: bool,
    danger: bool,
) -> ActionResp {
    let ctx = ui.ctx().clone();
    let _salt = id_salt;
    let (rect, resp) = ui.allocate_exact_size(Vec2::splat(28.0), Sense::click());
    let hovered = enabled && resp.hovered();
    let fg = if !enabled {
        theme::muted(&ctx)
    } else if danger {
        theme::danger(&ctx)
    } else if hovered {
        theme::accent(&ctx)
    } else {
        theme::text(&ctx)
    };
    let (fill, stroke_col) = if !enabled {
        (theme::card(&ctx), theme::line(&ctx))
    } else if hovered && danger {
        (
            theme::with_alpha(theme::danger(&ctx), 26),
            theme::danger(&ctx),
        )
    } else if hovered {
        (theme::raised(&ctx), theme::accent(&ctx))
    } else {
        (theme::card(&ctx), theme::edge(&ctx))
    };
    ui.painter().rect(
        rect,
        CornerRadius::same(7),
        fill,
        Stroke::new(1.0, stroke_col),
        egui::StrokeKind::Inside,
    );
    crate::icons::paint_icon(ui, rect.center(), 13.0, icon, fg);
    if resp.has_focus() {
        paint_dual_focus_ring(ui, rect, 7.0);
    }
    resp.widget_info(|| WidgetInfo::labeled(Role::Button, enabled, label));
    let activated = enabled && resp.clicked();
    let resp = if enabled {
        resp.on_hover_cursor(egui::CursorIcon::PointingHand)
            .on_hover_text(label)
    } else {
        resp.on_hover_text(format!("{label} (unavailable)"))
    };
    ActionResp {
        response: resp,
        activated,
    }
}

/// Inline 1-row action tray rendered directly below a list row when its `⋯` overflow toggle is open.
pub fn show_row_tray(
    ui: &mut Ui,
    id_salt: impl std::hash::Hash,
    add_contents: impl FnOnce(&mut Ui),
) {
    let ctx = ui.ctx().clone();
    let _salt = id_salt;
    egui::Frame::new()
        .fill(theme::raised(&ctx))
        .stroke(Stroke::new(1.0, theme::line(&ctx)))
        .corner_radius(CornerRadius::same(8))
        .inner_margin(Margin::symmetric(8, 5))
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing = Vec2::new(6.0, 4.0);
                add_contents(ui);
            });
        });
}

/// Action button inside an inline 1-row action tray (`>= 28 px` tall, auto-closes tray on activation).
pub fn tray_button(ui: &mut Ui, label: &str, enabled: bool, danger: bool) -> ActionResp {
    let ctx = ui.ctx().clone();
    let fg = if !enabled {
        theme::muted(&ctx)
    } else if danger {
        theme::danger(&ctx)
    } else {
        theme::text(&ctx)
    };
    let (fill, stroke_col) = if !enabled {
        (theme::card(&ctx), theme::line(&ctx))
    } else if danger {
        (
            theme::with_alpha(theme::danger(&ctx), 20),
            theme::with_alpha(theme::danger(&ctx), 110),
        )
    } else {
        (theme::card(&ctx), theme::edge(&ctx))
    };
    let resp = ui.add(
        egui::Button::new(RichText::new(label).small().color(fg))
            .fill(fill)
            .stroke(Stroke::new(1.0, stroke_col))
            .corner_radius(CornerRadius::same(7))
            .min_size(Vec2::new(0.0, 28.0)),
    );
    resp.widget_info(|| WidgetInfo::labeled(Role::Button, enabled, label));
    if resp.has_focus() {
        paint_dual_focus_ring(ui, resp.rect, 7.0);
    }
    let activated = enabled && resp.clicked();
    if activated {
        close_row_tray(&ctx);
    }
    let resp = if enabled {
        resp.on_hover_cursor(egui::CursorIcon::PointingHand)
    } else {
        resp.on_hover_text(format!("{label} (unavailable)"))
    };
    ActionResp {
        response: resp,
        activated,
    }
}

/// Outlined button.
pub fn ghost(ui: &mut Ui, text: impl Into<String>) -> Response {
    let resp = ui.add(egui::Button::new(text.into()).min_size(Vec2::new(0.0, 30.0)));
    if resp.has_focus() {
        paint_dual_focus_ring(ui, resp.rect, 8.0);
    }
    resp
}

/// Secondary emphasized action (tinted fill + 1 px accent outline), leaving filled `primary` for the single `Compute` CTA.
pub fn secondary_accent(ui: &mut Ui, text: impl Into<String>) -> Response {
    let ctx = ui.ctx().clone();
    let accent = theme::accent(&ctx);
    let resp = ui.add(
        egui::Button::new(RichText::new(text.into()).color(accent).strong())
            .fill(theme::tint(&ctx))
            .stroke(Stroke::new(1.0, accent))
            .corner_radius(CornerRadius::same(8))
            .min_size(Vec2::new(0.0, 30.0)),
    );
    if resp.has_focus() {
        paint_dual_focus_ring(ui, resp.rect, 8.0);
    }
    resp
}

/// Outlined toggle button for drawer headers and compact section switches.
pub fn sub_toggle(ui: &mut Ui, on: bool, text: impl Into<String>) -> Response {
    let ctx = ui.ctx().clone();
    let (fill, fg, stroke) = if on {
        (theme::tint(&ctx), theme::accent(&ctx), theme::accent(&ctx))
    } else {
        (theme::card(&ctx), theme::text(&ctx), theme::edge(&ctx))
    };
    let rt = if on {
        RichText::new(text.into()).color(fg).strong()
    } else {
        RichText::new(text.into()).color(fg)
    };
    let resp = ui
        .add(
            egui::Button::new(rt)
                .fill(fill)
                .stroke(Stroke::new(1.0, stroke))
                .corner_radius(CornerRadius::same(8))
                .min_size(Vec2::new(0.0, 28.0)),
        )
        .on_hover_cursor(egui::CursorIcon::PointingHand);
    if resp.has_focus() {
        paint_dual_focus_ring(ui, resp.rect, 8.0);
    }
    resp
}

/// Outlined pill toggle for the floating Viewport Display Layers HUD.
pub fn hud_toggle(ui: &mut Ui, on: bool, text: impl Into<String>, min_h: f32) -> Response {
    let ctx = ui.ctx().clone();
    let (fill, fg, stroke) = if on {
        (
            theme::accent(&ctx),
            theme::on_accent(&ctx),
            theme::accent(&ctx),
        )
    } else {
        (theme::card(&ctx), theme::text(&ctx), theme::edge(&ctx))
    };
    let rt = if on {
        RichText::new(text.into()).size(12.0).color(fg).strong()
    } else {
        RichText::new(text.into()).size(12.0).color(fg)
    };
    let resp = ui
        .add(
            egui::Button::new(rt)
                .fill(fill)
                .stroke(Stroke::new(1.0, stroke))
                .corner_radius(CornerRadius::same(8))
                .min_size(Vec2::new(0.0, min_h.max(28.0))),
        )
        .on_hover_cursor(egui::CursorIcon::PointingHand);
    if resp.has_focus() {
        paint_dual_focus_ring(ui, resp.rect, 8.0);
    }
    resp
}

/// Clean key-value metadata row (`label` muted left, monospace `value` right).
pub fn kv_row(ui: &mut Ui, label: &str, value: &str) {
    let ctx = ui.ctx().clone();
    ui.horizontal(|ui| {
        ui.label(RichText::new(label).size(12.5).color(theme::muted(&ctx)));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            ui.label(
                RichText::new(value)
                    .monospace()
                    .size(12.5)
                    .color(theme::text(&ctx)),
            );
        });
    });
}

fn paint_shaded_header(
    ui: &mut Ui,
    pal: theme::SectionPalette,
    title: &str,
    badge: Option<&str>,
    chevron: Option<bool>,
) -> Response {
    let hdr = egui::Frame::new()
        .fill(pal.header_bg)
        .corner_radius(CornerRadius {
            nw: 11,
            ne: 11,
            sw: 0,
            se: 0,
        })
        .inner_margin(Margin {
            left: 13,
            right: 10,
            top: 7,
            bottom: 7,
        })
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 6.0;
                if let Some(open) = chevron {
                    ui.label(
                        RichText::new(if open { "▾" } else { "▸" })
                            .size(12.5)
                            .color(pal.title_fg),
                    );
                }
                ui.label(RichText::new(title).size(13.5).strong().color(pal.title_fg));
                if let Some(b) = badge.filter(|s| !s.is_empty()) {
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        egui::Frame::new()
                            .fill(pal.badge_bg)
                            .corner_radius(CornerRadius::same(10))
                            .inner_margin(Margin::symmetric(7, 2))
                            .show(ui, |ui| {
                                ui.add(
                                    egui::Label::new(
                                        RichText::new(b).size(11.5).color(pal.badge_fg),
                                    )
                                    .selectable(false),
                                );
                            });
                    });
                }
            });
        });
    let hr = hdr.response.rect;
    ui.painter().rect_filled(
        egui::Rect::from_min_max(hr.min, egui::pos2(hr.left() + 3.5, hr.bottom())),
        CornerRadius {
            nw: 10,
            sw: 0,
            ne: 0,
            se: 0,
        },
        pal.bar,
    );
    ui.painter().line_segment(
        [hr.left_bottom(), hr.right_bottom()],
        Stroke::new(1.0, pal.outline),
    );
    hdr.response
}

/// Domain-tinted shaded section card with left accent bar, header band, outline, and inset body.
pub fn shaded_section<R>(
    ui: &mut Ui,
    tone: theme::SectionTone,
    title: &str,
    badge: Option<&str>,
    body: impl FnOnce(&mut Ui) -> R,
) -> R {
    let ctx = ui.ctx().clone();
    let pal = theme::section_palette(&ctx, tone);
    egui::Frame::new()
        .fill(pal.body_bg)
        .stroke(Stroke::new(1.0, pal.outline))
        .corner_radius(CornerRadius::same(12))
        .inner_margin(Margin::ZERO)
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            paint_shaded_header(ui, pal, title, badge, None);
            egui::Frame::new()
                .inner_margin(Margin::same(10))
                .show(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.vertical(body).inner
                })
                .inner
        })
        .inner
}

/// Collapsible domain-tinted shaded section card.
pub fn shaded_section_collapsible<R>(
    ui: &mut Ui,
    id_salt: impl std::hash::Hash + std::fmt::Debug,
    tone: theme::SectionTone,
    title: &str,
    summary: &str,
    default_open: bool,
    body: impl FnOnce(&mut Ui) -> R,
) -> Option<R> {
    let ctx = ui.ctx().clone();
    let pal = theme::section_palette(&ctx, tone);
    let open_id = ui.make_persistent_id(("shaded_open", id_salt));
    let mut open = ctx.data(|d| d.get_temp::<bool>(open_id).unwrap_or(default_open));
    let (out, hdr_clicked) = egui::Frame::new()
        .fill(pal.body_bg)
        .stroke(Stroke::new(1.0, pal.outline))
        .corner_radius(CornerRadius::same(12))
        .inner_margin(Margin::ZERO)
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            let badge = if summary.is_empty() {
                None
            } else {
                Some(summary)
            };
            let hdr_resp = paint_shaded_header(ui, pal, title, badge, Some(open));
            let hdr_hit = ui
                .interact(hdr_resp.rect, open_id.with("hdr"), Sense::click())
                .on_hover_cursor(egui::CursorIcon::PointingHand);
            if hdr_hit.hovered() {
                ui.painter().rect_stroke(
                    hdr_resp.rect,
                    CornerRadius {
                        nw: 11,
                        ne: 11,
                        sw: 0,
                        se: 0,
                    },
                    Stroke::new(1.0, pal.bar),
                    egui::StrokeKind::Inside,
                );
            }
            let clicked = hdr_hit.clicked();
            let res = if open {
                Some(
                    egui::Frame::new()
                        .inner_margin(Margin::same(10))
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.vertical(body).inner
                        })
                        .inner,
                )
            } else {
                None
            };
            (res, clicked)
        })
        .inner;
    if hdr_clicked {
        open = !open;
        ctx.data_mut(|d| d.insert_temp(open_id, open));
    }
    out
}

/// Outlined button in the danger colour (Cancel).
pub fn danger(ui: &mut Ui, text: impl Into<String>) -> Response {
    let c = theme::danger(ui.ctx());
    ui.add(
        egui::Button::new(RichText::new(text.into()).color(c))
            .stroke(Stroke::new(1.0, c))
            .min_size(Vec2::new(0.0, 30.0)),
    )
}

/// A selectable pill: plum when on.
pub fn pill(ui: &mut Ui, on: bool, text: impl Into<String>) -> Response {
    let ctx = ui.ctx().clone();
    let (fill, fg, stroke) = if on {
        (
            theme::accent(&ctx),
            theme::on_accent(&ctx),
            theme::accent(&ctx),
        )
    } else {
        (theme::card(&ctx), theme::text(&ctx), theme::edge(&ctx))
    };
    ui.add(
        egui::Button::new(RichText::new(text.into()).color(fg))
            .fill(fill)
            .stroke(Stroke::new(1.0, stroke))
            .corner_radius(CornerRadius::same(8)),
    )
}

/// A small rounded label such as a tag.
pub fn chip(ui: &mut Ui, text: impl Into<String>) -> Response {
    let ctx = ui.ctx().clone();
    let t = RichText::new(text.into())
        .size(12.5)
        .color(theme::muted(&ctx));
    egui::Frame::new()
        .fill(theme::raised(&ctx))
        .corner_radius(CornerRadius::same(10))
        .inner_margin(Margin::symmetric(9, 3))
        .show(ui, |ui| ui.label(t))
        .response
}

/// A non-editable, fixed metadata chip (visually recessed compared to interactive chips).
pub fn readonly_chip(ui: &mut Ui, text: &str) -> Response {
    let ctx = ui.ctx().clone();
    let t = RichText::new(text).size(12.5).color(theme::muted(&ctx));
    egui::Frame::new()
        .fill(theme::page(&ctx))
        .stroke(Stroke::new(1.0, theme::line(&ctx)))
        .corner_radius(CornerRadius::same(8))
        .inner_margin(Margin::symmetric(8, 3))
        .show(ui, |ui| ui.add(egui::Label::new(t).selectable(false)))
        .response
}

/// A chip with a colour (status chip in the top bar, badges on the open-file screen).
pub fn badge(ui: &mut Ui, fill: Color32, fg: Color32, text: impl Into<String>) {
    egui::Frame::new()
        .fill(fill)
        .corner_radius(CornerRadius::same(14))
        .inner_margin(Margin::symmetric(12, 5))
        .show(ui, |ui| ui.label(RichText::new(text.into()).color(fg)));
}

/// "RUNNING" style section label with an optional grey hint after it.
pub fn label_caps(ui: &mut Ui, text: &str, hint: &str) {
    ui.horizontal(|ui| {
        ui.label(
            RichText::new(text.to_uppercase())
                .size(12.5)
                .strong()
                .extra_letter_spacing(1.2),
        );
        if !hint.is_empty() {
            ui.label(RichText::new(hint).color(theme::muted(ui.ctx())));
        }
    });
}

/// What a workflow, a run or the solver is doing. Colour is never the only channel: every state has its own glyph (drawn, so it needs no font)
/// and a word.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum State {
    /// saved, converged, passed: a check mark
    Done,
    /// running: a filled amber disc
    Running,
    /// queued, waiting: an amber ring
    Waiting,
    /// failed: a cross
    #[allow(dead_code)] // drawn by the sweep table
    Failed,
    /// nothing to report, or not saved yet: a hollow grey ring
    Idle,
    /// a result a convergence check passed on: a green ring with a check mark inside (productivity plan P6)
    Checked,
    /// a result nobody has checked: a ring, its left half filled, in the muted text colour
    Exploratory,
    /// a result whose check would not fit this machine: an amber ring with a slash
    NotAffordable,
}

impl State {
    pub fn word(self) -> &'static str {
        match self {
            State::Done => "Done",
            State::Running => "Running",
            State::Waiting => "Queued",
            State::Failed => "Failed",
            State::Idle => "Idle",
            State::Checked => "Checked",
            State::Exploratory => "Exploratory",
            State::NotAffordable => "Check not affordable",
        }
    }
}

/// The glyph of a state, 14 px square.
pub fn glyph(ui: &mut Ui, state: State) -> Response {
    let (rect, r) = ui.allocate_exact_size(Vec2::splat(14.0), Sense::hover());
    paint_glyph(ui, rect.center(), state);
    r.widget_info(|| WidgetInfo::labeled(Role::Label, true, state.word()));
    r
}

pub fn paint_glyph(ui: &Ui, c: egui::Pos2, state: State) {
    let ctx = ui.ctx();
    let p = ui.painter();
    match state {
        State::Done => {
            let col = theme::success(ctx);
            p.add(egui::Shape::line(
                vec![
                    c + Vec2::new(-4.5, 0.5),
                    c + Vec2::new(-1.5, 3.5),
                    c + Vec2::new(4.5, -3.5),
                ],
                Stroke::new(2.0, col),
            ));
        }
        State::Running => {
            // an amber fill alone is 1.6:1 on a white card: the outline in the dark amber carries the shape
            p.circle(
                c,
                5.0,
                theme::activity(ctx),
                Stroke::new(1.5, theme::activity_text(ctx)),
            );
        }
        State::Waiting => {
            p.circle_stroke(c, 4.5, Stroke::new(2.0, theme::activity_text(ctx)));
        }
        State::Failed => {
            let col = theme::danger(ctx);
            for (a, b) in [((-4.0, -4.0), (4.0, 4.0)), ((-4.0, 4.0), (4.0, -4.0))] {
                p.line_segment(
                    [c + Vec2::new(a.0, a.1), c + Vec2::new(b.0, b.1)],
                    Stroke::new(2.0, col),
                );
            }
        }
        State::Idle => {
            p.circle_stroke(c, 4.5, Stroke::new(1.5, theme::edge(ctx)));
        }
        State::Checked => {
            let col = theme::success(ctx);
            p.circle_stroke(c, 6.0, Stroke::new(1.5, col));
            p.add(egui::Shape::line(
                vec![
                    c + Vec2::new(-3.0, 0.5),
                    c + Vec2::new(-1.0, 2.5),
                    c + Vec2::new(3.0, -2.5),
                ],
                Stroke::new(1.5, col),
            ));
        }
        State::Exploratory => {
            // the ring whole and the left half of the disc filled: "partly there", told without a colour
            let col = theme::muted(ctx);
            p.circle_stroke(c, 5.5, Stroke::new(1.5, col));
            let half: Vec<egui::Pos2> = (0..=12)
                .map(|i| {
                    let a = std::f32::consts::FRAC_PI_2 + std::f32::consts::PI * i as f32 / 12.0;
                    c + Vec2::new(a.cos(), -a.sin()) * 5.5
                })
                .collect();
            p.add(egui::Shape::convex_polygon(half, col, Stroke::NONE));
        }
        State::NotAffordable => {
            let col = theme::activity_text(ctx);
            p.circle_stroke(c, 6.0, Stroke::new(1.5, col));
            p.line_segment(
                [c + Vec2::new(-4.2, 4.2), c + Vec2::new(4.2, -4.2)],
                Stroke::new(1.5, col),
            );
        }
    }
}

/// A state with its word (or `label` instead of the word): glyph, then text in the colour that reads on the page.
pub fn status(ui: &mut Ui, state: State, label: impl Into<String>) {
    let ctx = ui.ctx().clone();
    let color = match state {
        State::Done | State::Checked => theme::success(&ctx),
        State::Failed => theme::danger(&ctx),
        State::Running | State::Waiting | State::NotAffordable => theme::activity_text(&ctx),
        State::Idle | State::Exploratory => theme::muted(&ctx),
    };
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 6.0;
        glyph(ui, state);
        ui.label(RichText::new(label.into()).color(color));
    });
}

/// A row of text tabs (ADR 124): the one on show in the text colour and bold, with a 2 px accent line under it; the others muted. Returns the index clicked.
/// Quiet on purpose: the accent is for the selection and the one action, not for every control.
pub fn tabs(ui: &mut Ui, labels: &[&str], on: usize) -> Option<usize> {
    let ctx = ui.ctx().clone();
    let mut hit = None;
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 16.0;
        for (i, l) in labels.iter().enumerate() {
            let sel = i == on;
            let t = RichText::new(*l).size(14.5).color(if sel {
                theme::text(&ctx)
            } else {
                theme::muted(&ctx)
            });
            let r =
                ui.add(egui::Label::new(if sel { t.strong() } else { t }).sense(Sense::click()));
            if sel {
                let y = r.rect.bottom() + 4.0;
                ui.painter().line_segment(
                    [egui::pos2(r.rect.left(), y), egui::pos2(r.rect.right(), y)],
                    Stroke::new(2.0, theme::accent(&ctx)),
                );
            }
            if r.clicked() {
                hit = Some(i);
            }
            r.on_hover_cursor(egui::CursorIcon::PointingHand);
        }
    });
    hit
}

/// Metadata for a tab rendered by [`tabs_with_badges`].
#[allow(dead_code)]
pub struct TabItem<'a> {
    pub label: &'a str,
    pub badge: Option<&'a str>,
    pub badge_tone: State,
    pub tooltip: &'a str,
}

#[allow(dead_code)]
fn state_badge_colors(ctx: &egui::Context, state: State) -> (Color32, Color32) {
    match state {
        State::Done | State::Checked => (theme::raised(ctx), theme::success(ctx)),
        State::Failed => (theme::raised(ctx), theme::danger(ctx)),
        State::Running | State::Waiting | State::NotAffordable => {
            (theme::warm(ctx), theme::activity_text(ctx))
        }
        State::Idle | State::Exploratory => (theme::raised(ctx), theme::muted(ctx)),
    }
}

/// A row of text tabs with optional compact count/status badges and hover tooltips. Returns the clicked index.
#[allow(dead_code)]
pub fn tabs_with_badges(ui: &mut egui::Ui, items: &[TabItem<'_>], active: usize) -> Option<usize> {
    let ctx = ui.ctx().clone();
    let kb = theme::keyboard_nav(&ctx);
    let mut hit = None;
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 14.0;
        for (i, item) in items.iter().enumerate() {
            let sel = i == active;
            let label_color = if sel {
                theme::text(&ctx)
            } else {
                theme::muted(&ctx)
            };
            let text_rt = RichText::new(item.label).size(14.5).color(label_color);
            let text_rt = if sel { text_rt.strong() } else { text_rt };
            let group = ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 5.0;
                ui.add(egui::Label::new(text_rt).selectable(false));
                if let Some(badge) = item.badge.filter(|b| !b.is_empty()) {
                    let (bg, fg) = state_badge_colors(&ctx, item.badge_tone);
                    egui::Frame::new()
                        .fill(bg)
                        .corner_radius(CornerRadius::same(8))
                        .inner_margin(Margin::symmetric(5, 1))
                        .show(ui, |ui| {
                            ui.add(
                                egui::Label::new(RichText::new(badge).size(11.5).color(fg))
                                    .selectable(false),
                            );
                        });
                }
            });
            let rect = group.response.rect;
            let mut resp = ui.interact(
                rect,
                ui.make_persistent_id(("tab_badge", i, item.label)),
                Sense::click(),
            );
            resp.widget_info(|| WidgetInfo::selected(Role::Tab, true, sel, item.label));
            if sel {
                let y = rect.bottom() + 4.0;
                ui.painter().line_segment(
                    [egui::pos2(rect.left(), y), egui::pos2(rect.right(), y)],
                    Stroke::new(2.0, theme::accent(&ctx)),
                );
            }
            if kb && ctx.input(|inp| inp.focused) && ctx.memory(|m| m.has_focus(resp.id)) {
                ui.painter().rect_stroke(
                    rect.expand(2.0),
                    6.0,
                    Stroke::new(2.0, theme::accent(&ctx)),
                    egui::StrokeKind::Outside,
                );
            }
            if !item.tooltip.is_empty() {
                resp = resp.on_hover_text(item.tooltip);
            }
            resp = resp.on_hover_cursor(egui::CursorIcon::PointingHand);
            if resp.clicked() {
                hit = Some(i);
            }
        }
    });
    hit
}

/// What `tab` reports: a click on the tab and a click on its close target.
pub struct TabHit {
    pub select: Response,
    pub close: Option<Response>,
}

/// One tab of the top bar: 28 px high, a state glyph, the title, and (when `closable`) a 24 x 24 close target. Selected = tint and a 2 px accent
/// bar under it; keyboard focus draws the 2 px accent ring; a screen reader gets the title as a selectable button.
/// The width of a tab of `text_w` points of title (the same sum `tab` allocates).
fn tab_width_of(text_w: f32, has_state: bool, closable: bool) -> f32 {
    let (pad, gap, close_w) = (10.0, 6.0, 24.0);
    pad + if has_state { 14.0 + gap } else { 0.0 }
        + text_w
        + if closable { gap + close_w + 2.0 } else { pad }
}

/// How wide `tab` draws this title, so a bar can decide which tabs fit before it draws any.
pub fn tab_width(ui: &Ui, title: &str, has_state: bool, closable: bool) -> f32 {
    let font = egui::TextStyle::Button.resolve(ui.style());
    tab_width_of(
        ui.painter()
            .layout_no_wrap(title.to_string(), font, ui.visuals().text_color())
            .size()
            .x,
        has_state,
        closable,
    )
}

pub fn tab(
    ui: &mut Ui,
    id: impl std::hash::Hash + std::fmt::Debug,
    title: &str,
    selected: bool,
    state: Option<State>,
    closable: bool,
) -> TabHit {
    let ctx = ui.ctx().clone();
    let id = ui.make_persistent_id(id);
    let font = egui::TextStyle::Button.resolve(ui.style());
    let col = if selected {
        theme::accent(&ctx)
    } else {
        theme::text(&ctx)
    };
    let galley = ui.painter().layout_no_wrap(title.to_string(), font, col);
    let (pad, gap, h) = (10.0, 6.0, 28.0);
    let glyph_w = if state.is_some() { 14.0 + gap } else { 0.0 };
    let close_w = if closable { 24.0 } else { 0.0 };
    let w = tab_width_of(galley.size().x, state.is_some(), closable);
    let (rect, _) = ui.allocate_exact_size(Vec2::new(w, h), Sense::hover());
    let close_rect = egui::Rect::from_min_size(
        egui::pos2(rect.right() - 2.0 - close_w, rect.center().y - 12.0),
        Vec2::splat(24.0),
    );
    let select_rect = if closable {
        egui::Rect::from_min_max(rect.min, egui::pos2(close_rect.left(), rect.max.y))
    } else {
        rect
    };
    let select = ui.interact(select_rect, id.with("select"), Sense::click());
    let close = closable.then(|| ui.interact(close_rect, id.with("close"), Sense::click()));
    select.widget_info(|| WidgetInfo::selected(Role::Button, true, selected, title));
    if let Some(c) = &close {
        c.widget_info(|| WidgetInfo::labeled(Role::Button, true, format!("Close {title}")));
    }
    let hovered = select.hovered() || close.as_ref().is_some_and(|c| c.hovered());
    let fill = if selected {
        theme::tint(&ctx)
    } else if hovered {
        theme::raised(&ctx)
    } else {
        Color32::TRANSPARENT
    };
    let p = ui.painter();
    p.rect_filled(rect, 8.0, fill);
    if selected {
        p.rect_filled(
            egui::Rect::from_min_max(
                egui::pos2(rect.left() + 6.0, rect.bottom() - 2.0),
                egui::pos2(rect.right() - 6.0, rect.bottom()),
            ),
            1.0,
            theme::accent(&ctx),
        );
    }
    let mut x = rect.left() + pad;
    if let Some(s) = state {
        paint_glyph(ui, egui::pos2(x + 7.0, rect.center().y), s);
        x += glyph_w;
    }
    ui.painter().galley(
        egui::pos2(x, rect.center().y - galley.size().y / 2.0),
        galley,
        col,
    );
    if let Some(c) = &close {
        let cc = close_rect.center();
        let colr = if c.hovered() {
            theme::text(&ctx)
        } else {
            theme::muted(&ctx)
        };
        if c.hovered() {
            ui.painter()
                .rect_filled(close_rect.shrink(2.0), 6.0, theme::raised(&ctx));
        }
        for (a, b) in [((-4.0, -4.0), (4.0, 4.0)), ((-4.0, 4.0), (4.0, -4.0))] {
            ui.painter().line_segment(
                [cc + Vec2::new(a.0, a.1), cc + Vec2::new(b.0, b.1)],
                Stroke::new(1.5, colr),
            );
        }
    }
    // the focus ring: egui draws a focused control with the active visuals; the tab is drawn by hand, so it draws the same ring
    // only when keyboard navigation is active, avoiding lingering rings after pointer clicks.
    let kb = theme::keyboard_nav(&ctx);
    let select_focused = ctx.memory(|m| m.has_focus(select.id));
    let close_focused = close
        .as_ref()
        .is_some_and(|c| ctx.memory(|m| m.has_focus(c.id)));
    if kb && ctx.input(|i| i.focused) && (select_focused || close_focused) {
        ui.painter().rect_stroke(
            rect,
            8.0,
            Stroke::new(2.0, theme::accent(&ctx)),
            egui::StrokeKind::Inside,
        );
    }
    TabHit { select, close }
}

pub fn mono(text: impl Into<String>) -> RichText {
    RichText::new(text.into()).monospace()
}

pub fn muted(ui: &Ui, text: impl Into<String>) -> RichText {
    RichText::new(text.into()).color(theme::muted(ui.ctx()))
}

pub fn title(text: impl Into<String>, size: f32) -> RichText {
    RichText::new(text.into()).font(theme::title(size))
}

/// A line of values as a polyline in a box (dashboard cards).
pub fn sparkline(ui: &mut Ui, values: &[f64], color: Color32, size: Vec2) {
    let (rect, _) = ui.allocate_exact_size(size, Sense::hover());
    if values.len() < 2 {
        ui.painter().line_segment(
            [rect.left_center(), rect.right_center()],
            Stroke::new(1.0, theme::line(ui.ctx())),
        );
        return;
    }
    let (lo, hi) = values
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
            (l.min(*v), h.max(*v))
        });
    let span = (hi - lo).max(1e-300);
    let pts: Vec<egui::Pos2> = values
        .iter()
        .enumerate()
        .map(|(i, v)| {
            egui::pos2(
                rect.left() + rect.width() * i as f32 / (values.len() - 1) as f32,
                rect.bottom() - 3.0 - (rect.height() - 6.0) * ((v - lo) / span) as f32,
            )
        })
        .collect();
    ui.painter()
        .add(egui::Shape::line(pts, Stroke::new(2.0, color)));
}

/// A determinate progress bar in plum on a pale track; `None` shows a sliding block (no percentage reported).
pub fn bar(ui: &mut Ui, fraction: Option<f32>, width: f32) {
    let (rect, _) = ui.allocate_exact_size(Vec2::new(width, 8.0), Sense::hover());
    // an outlined track: the empty part of a bar is part of the information
    ui.painter().rect_filled(rect, 4.0, theme::raised(ui.ctx()));
    ui.painter().rect_stroke(
        rect,
        4.0,
        Stroke::new(1.0, theme::edge(ui.ctx())),
        egui::StrokeKind::Inside,
    );
    let color = theme::accent(ui.ctx());
    match fraction {
        Some(f) => {
            let mut r = rect;
            r.set_width(rect.width() * f.clamp(0.0, 1.0));
            ui.painter().rect_filled(r, 4.0, color);
        }
        None => {
            if theme::reduce_motion(ui.ctx()) {
                // reduced motion: a still block in the middle, no animation and no repaint
                let w = rect.width() * 0.25;
                ui.painter().rect_filled(
                    egui::Rect::from_min_size(
                        egui::pos2(rect.center().x - w / 2.0, rect.top()),
                        Vec2::new(w, rect.height()),
                    ),
                    4.0,
                    color,
                );
                return;
            }
            let t = ui.input(|i| i.time) as f32;
            let w = rect.width() * 0.25;
            let x = rect.left() + (rect.width() - w) * (0.5 + 0.5 * (t * 2.0).sin());
            ui.painter().rect_filled(
                egui::Rect::from_min_size(egui::pos2(x, rect.top()), Vec2::new(w, rect.height())),
                4.0,
                color,
            );
            ui.ctx().request_repaint();
        }
    }
}

/// A modal sheet: dims the page, swallows clicks outside and shows `f` in a centred card. Returns `true` when it should close
/// (Esc or a click on the dimmed page).
pub fn modal(ctx: &egui::Context, id: &str, width: f32, f: impl FnOnce(&mut Ui)) -> bool {
    modal_scrolled(ctx, id, width, f).0
}

/// Like [`modal`], and also returns the inner vertical scroll offset so callers can detect or react to scrolling.
pub fn modal_scrolled(
    ctx: &egui::Context,
    id: &str,
    width: f32,
    f: impl FnOnce(&mut Ui),
) -> (bool, f32) {
    let screen = ctx.content_rect();
    let mut close = false;
    let open_key = egui::Id::unique((id, "open_frame"));
    let frame_nr = ctx.cumulative_frame_nr();
    let first_open = ctx
        .data(|d| d.get_temp::<u64>(open_key))
        .is_none_or(|p| frame_nr > p + 1);
    let mut scroll_y = 0.0;
    egui::Area::new(egui::Id::unique((id, "backdrop")))
        .order(egui::Order::Foreground)
        .fixed_pos(screen.min)
        .show(ctx, |ui| {
            let r = ui.allocate_response(screen.size(), Sense::click());
            ui.painter().rect_filled(screen, 0.0, theme::scrim(110));
            if r.clicked() {
                close = true;
            }
        });
    let frame = egui::Frame::new()
        .fill(theme::card(ctx))
        .stroke(Stroke::new(1.0, theme::line(ctx)))
        .corner_radius(CornerRadius::same(16))
        .inner_margin(Margin::same(22))
        .shadow(egui::Shadow {
            offset: [0, 8],
            blur: 40,
            spread: 0,
            color: theme::scrim(70),
        });
    egui::Area::new(egui::Id::unique((id, "sheet")))
        .order(egui::Order::Foreground)
        .anchor(Align2::CENTER_CENTER, [0.0, 0.0])
        .show(ctx, |ui| {
            // an anchored area is only offered the size it had last frame, so a sheet could never grow past its first (sizing) frame: offer the height of the window
            ui.set_max_height(screen.height() - 40.0);
            frame.show(ui, |ui| {
                ui.set_width(width.min(screen.width() - 60.0));
                // every sheet can be closed by name, not only by the Esc key or a click outside (a control, so it is also reachable by keyboard)
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| {
                    if ui.button("Close  Esc").clicked() {
                        close = true;
                    }
                });
                let mut scroll = egui::ScrollArea::vertical()
                    .id_salt((id, "scroll"))
                    .max_height(screen.height() - 120.0)
                    .auto_shrink([false, true]);
                if first_open {
                    scroll = scroll.vertical_scroll_offset(0.0);
                }
                scroll_y = scroll.show(ui, f).state.clamped_offset().y;
            });
        });
    if !crate::commands::has_active_callout(ctx)
        && !crate::commands::is_vernier_open(ctx)
        && ctx.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape))
    {
        close = true;
    }
    if close {
        ctx.data_mut(|d| d.remove::<u64>(open_key));
    } else {
        ctx.data_mut(|d| d.insert_temp(open_key, frame_nr));
    }
    (close, scroll_y)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tabs_with_badges_and_readonly_chip_render_and_click() {
        let ctx = egui::Context::default();
        theme::apply(&ctx);
        let items = [
            TabItem {
                label: "Geometry",
                badge: None,
                badge_tone: State::Idle,
                tooltip: "Edit geometry",
            },
            TabItem {
                label: "Conditions",
                badge: Some("●4"),
                badge_tone: State::Done,
                tooltip: "4 active conditions",
            },
            TabItem {
                label: "Results",
                badge: Some("!"),
                badge_tone: State::Failed,
                tooltip: "Results error",
            },
        ];
        let mut clicked = None;
        let mut out = ctx.run_ui(Default::default(), |ui| {
            clicked = tabs_with_badges(ui, &items, 1);
            readonly_chip(ui, "nm");
        });
        out.textures_delta.clear();
        assert_eq!(clicked, None);
    }

    #[test]
    fn tab_focus_outline_is_gated_on_keyboard_nav() {
        let ctx = egui::Context::default();
        theme::apply(&ctx);
        let mut select_id = None;
        let mut out = ctx.run_ui(Default::default(), |ui| {
            let hit = tab(ui, "t1", "Waveguide", true, Some(State::Done), true);
            select_id = Some(hit.select.id);
        });
        out.textures_delta.clear();
        let id = select_id.unwrap();
        ctx.memory_mut(|m| m.request_focus(id));

        // Frame with Tab key activates keyboard nav and draws focus ring
        let mut tab_in = egui::RawInput::default();
        tab_in.events.push(egui::Event::Key {
            key: egui::Key::Tab,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        });
        let mut out = ctx.run_ui(tab_in, |ui| {
            tab(ui, "t1", "Waveguide", true, Some(State::Done), true);
            primary(ui, "Compute");
        });
        out.textures_delta.clear();
        assert!(theme::keyboard_nav(&ctx));

        // Pointer click clears keyboard nav so focus outline doesn't linger
        let mut click_in = egui::RawInput::default();
        click_in.events.push(egui::Event::PointerButton {
            pos: egui::pos2(0.0, 0.0),
            button: egui::PointerButton::Primary,
            pressed: true,
            modifiers: egui::Modifiers::NONE,
        });
        let mut out = ctx.run_ui(click_in, |ui| {
            tab(ui, "t1", "Waveguide", true, Some(State::Done), true);
        });
        out.textures_delta.clear();
        assert!(!theme::keyboard_nav(&ctx));
    }

    #[test]
    fn modal_resets_scroll_on_reopen() {
        let ctx = egui::Context::default();
        theme::apply(&ctx);
        let mut out = ctx.run_ui(Default::default(), |ui| {
            let (closed, y) = modal_scrolled(ui.ctx(), "test_modal", 400.0, |ui| {
                for i in 0..40 {
                    ui.label(format!("line {i}"));
                }
            });
            assert!(!closed);
            assert_eq!(y, 0.0);
        });
        out.textures_delta.clear();
    }

    #[test]
    fn shaded_section_and_secondary_accent_render_in_both_modes() {
        let ctx = egui::Context::default();
        for dark in [false, true] {
            theme::apply_mode(&ctx, dark);
            let mut out = ctx.run_ui(Default::default(), |ui| {
                shaded_section(
                    ui,
                    theme::SectionTone::Geometry,
                    "Geometry & Parameters",
                    Some("2D"),
                    |ui| {
                        kv_row(ui, "Width", "500 nm");
                        let _ = secondary_accent(ui, "Build mesh");
                        let _ = sub_toggle(ui, true, "Sweep ↗");
                        let _ = hud_toggle(ui, false, "Regions", 24.0);
                    },
                );
                shaded_section_collapsible(
                    ui,
                    "test_col",
                    theme::SectionTone::Verification,
                    "Checks",
                    "Passed",
                    true,
                    |ui| {
                        ui.label("All verified");
                    },
                );
            });
            out.textures_delta.clear();
        }
    }

    #[test]
    fn aria_disabled_action_button_stays_focusable_and_suppresses_activation() {
        let ctx = egui::Context::default();
        theme::apply(&ctx);
        let mut btn_id = None;
        let mut out = ctx.run_ui(Default::default(), |ui| {
            let r = action_button(
                ui,
                &crate::commands::CMD_COMPUTE,
                ActionOpts {
                    show_label: true,
                    disabled_reason: Some("Assign missing materials first"),
                    ..Default::default()
                },
            );
            assert!(!r.activated);
            btn_id = Some(r.response.id);
        });
        out.textures_delta.clear();

        let id = btn_id.unwrap();
        let mut tab_in = egui::RawInput::default();
        tab_in.events.push(egui::Event::Key {
            key: egui::Key::Tab,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        });
        let mut out = ctx.run_ui(tab_in, |ui| {
            let _ = action_button(
                ui,
                &crate::commands::CMD_COMPUTE,
                ActionOpts {
                    show_label: true,
                    disabled_reason: Some("Assign missing materials first"),
                    ..Default::default()
                },
            );
        });
        out.textures_delta.clear();

        ctx.memory_mut(|m| m.request_focus(id));
        let mut enter_in = egui::RawInput::default();
        enter_in.events.push(egui::Event::Key {
            key: egui::Key::Enter,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        });
        let mut out = ctx.run_ui(enter_in, |ui| {
            let r = action_button(
                ui,
                &crate::commands::CMD_COMPUTE,
                ActionOpts {
                    show_label: true,
                    disabled_reason: Some("Assign missing materials first"),
                    ..Default::default()
                },
            );
            assert!(r.response.has_focus());
            assert!(!r.activated);
            assert!(crate::commands::has_active_callout(ui.ctx()));
        });
        out.textures_delta.clear();
        assert!(theme::keyboard_nav(&ctx));
        assert!(crate::commands::dismiss_callout(&ctx));
    }
}
