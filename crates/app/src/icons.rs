// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified geometric vector icon painter (Nyx v0.8):
//! Zero raw Unicode glyphs (`↶`, `↷`, `‹`, `›`, `×`, `⋯`, `#`, `↗`) and zero `Color32` literals.
//! Every icon scales cleanly around a logical center with 1.5 px strokes (`>= 3:1` WCAG 1.4.11).

use eframe::egui::{self, Color32, Pos2, Rect, Shape, Stroke, Vec2};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[allow(dead_code)]
pub enum Icon {
    Close,
    Search,
    Settings,
    Overflow,
    MoveUp,
    MoveDown,
    ZoomIn,
    ZoomOut,
    Undo,
    Redo,
    Overview,
    Geom,
    Physics,
    Study,
    Results,
    Guardrail,
    ThemeDark,
    ThemeLight,
    ChevronLeft,
    ChevronRight,
    ChevronDown,
    Pin,
    Play,
    Script,
    Help,
    Check,
    Duplicate,
    EyeOff,
    Trash,
    Copy,
    Fit,
    Layers,
    Slice,
    Split,
}

impl Icon {
    #[allow(dead_code)]
    pub const ALL: [Icon; 34] = [
        Icon::Close,
        Icon::Search,
        Icon::Settings,
        Icon::Overflow,
        Icon::MoveUp,
        Icon::MoveDown,
        Icon::ZoomIn,
        Icon::ZoomOut,
        Icon::Undo,
        Icon::Redo,
        Icon::Overview,
        Icon::Geom,
        Icon::Physics,
        Icon::Study,
        Icon::Results,
        Icon::Guardrail,
        Icon::ThemeDark,
        Icon::ThemeLight,
        Icon::ChevronLeft,
        Icon::ChevronRight,
        Icon::ChevronDown,
        Icon::Pin,
        Icon::Play,
        Icon::Script,
        Icon::Help,
        Icon::Check,
        Icon::Duplicate,
        Icon::EyeOff,
        Icon::Trash,
        Icon::Copy,
        Icon::Fit,
        Icon::Layers,
        Icon::Slice,
        Icon::Split,
    ];
}

/// Draws `icon` centered at `c` within an approximate `size × size` square box using `color`.
pub fn paint_icon(ui: &egui::Ui, c: Pos2, size: f32, icon: Icon, color: Color32) {
    let p = ui.painter();
    let sc = (size / 14.0).clamp(0.65, 2.5);
    let sw = (1.5 * sc.sqrt()).clamp(1.25, 2.2);
    let s = Stroke::new(sw, color);
    let pt = |dx: f32, dy: f32| c + Vec2::new(dx * sc, dy * sc);

    match icon {
        Icon::Close => {
            p.line_segment([pt(-4.0, -4.0), pt(4.0, 4.0)], s);
            p.line_segment([pt(4.0, -4.0), pt(-4.0, 4.0)], s);
        }
        Icon::Search => {
            p.circle_stroke(pt(-1.0, -1.0), 4.0 * sc, s);
            p.line_segment([pt(2.0, 2.0), pt(5.2, 5.2)], s);
        }
        Icon::Settings => {
            // Toothed 8-tooth cogwheel outline (unmistakably distinct from ThemeLight sun rays).
            let mut ring = Vec::with_capacity(33);
            let inner_r = 4.4 * sc;
            let outer_r = 6.2 * sc;
            let n_teeth = 8usize;
            for i in 0..n_teeth {
                let a0 = (i as f32) * std::f32::consts::TAU / (n_teeth as f32);
                let step = std::f32::consts::TAU / (n_teeth as f32);
                for &(ang, r) in &[
                    (a0 - step * 0.22, inner_r),
                    (a0 - step * 0.13, outer_r),
                    (a0 + step * 0.13, outer_r),
                    (a0 + step * 0.22, inner_r),
                ] {
                    ring.push(c + Vec2::new(ang.cos() * r, ang.sin() * r));
                }
            }
            ring.push(ring[0]);
            p.add(Shape::line(ring, s));
            p.circle_stroke(c, 2.1 * sc, s);
        }
        Icon::Overflow => {
            for dx in [-4.0_f32, 0.0, 4.0] {
                p.circle_filled(pt(dx, 0.0), 1.2 * sc, color);
            }
        }
        Icon::MoveUp => {
            p.line_segment([pt(0.0, 4.5), pt(0.0, -4.5)], s);
            p.line_segment([pt(-3.5, -1.0), pt(0.0, -4.5)], s);
            p.line_segment([pt(3.5, -1.0), pt(0.0, -4.5)], s);
        }
        Icon::MoveDown => {
            p.line_segment([pt(0.0, -4.5), pt(0.0, 4.5)], s);
            p.line_segment([pt(-3.5, 1.0), pt(0.0, 4.5)], s);
            p.line_segment([pt(3.5, 1.0), pt(0.0, 4.5)], s);
        }
        Icon::ZoomIn => {
            p.line_segment([pt(-4.2, 0.0), pt(4.2, 0.0)], s);
            p.line_segment([pt(0.0, -4.2), pt(0.0, 4.2)], s);
        }
        Icon::ZoomOut => {
            p.line_segment([pt(-4.2, 0.0), pt(4.2, 0.0)], s);
        }
        Icon::Undo => {
            // Leftward U-turn arrow
            let pts = vec![
                pt(-3.8, -1.5),
                pt(1.5, -1.5),
                pt(3.8, -0.5),
                pt(4.5, 1.5),
                pt(3.8, 3.5),
                pt(1.5, 4.5),
                pt(-1.0, 4.5),
            ];
            p.add(Shape::line(pts, s));
            p.line_segment([pt(-4.0, -1.5), pt(-1.6, -3.9)], s);
            p.line_segment([pt(-4.0, -1.5), pt(-1.6, 0.9)], s);
        }
        Icon::Redo => {
            // Rightward U-turn arrow
            let pts = vec![
                pt(3.8, -1.5),
                pt(-1.5, -1.5),
                pt(-3.8, -0.5),
                pt(-4.5, 1.5),
                pt(-3.8, 3.5),
                pt(-1.5, 4.5),
                pt(1.0, 4.5),
            ];
            p.add(Shape::line(pts, s));
            p.line_segment([pt(4.0, -1.5), pt(1.6, -3.9)], s);
            p.line_segment([pt(4.0, -1.5), pt(1.6, 0.9)], s);
        }
        Icon::Overview => {
            for (dx, dy) in [(-4.0, -4.0), (1.0, -4.0), (-4.0, 1.0), (1.0, 1.0)] {
                let r = Rect::from_min_size(pt(dx, dy), Vec2::splat(3.5 * sc));
                p.rect_stroke(r, 1.0 * sc, s, egui::StrokeKind::Middle);
            }
        }
        Icon::Geom => {
            let pts = vec![
                pt(0.0, -6.5),
                pt(6.0, -3.0),
                pt(6.0, 3.5),
                pt(0.0, 6.5),
                pt(-6.0, 3.5),
                pt(-6.0, -3.0),
                pt(0.0, -6.5),
            ];
            p.add(Shape::line(pts, s));
            p.line_segment([pt(-6.0, -3.0), c], s);
            p.line_segment([pt(6.0, -3.0), c], s);
            p.line_segment([c, pt(0.0, 6.5)], s);
        }
        Icon::Physics => {
            let pts: Vec<Pos2> = (-6..=6)
                .map(|i| {
                    let t = i as f32 / 6.0;
                    pt(i as f32, -(t * std::f32::consts::PI).sin() * 4.5)
                })
                .collect();
            p.add(Shape::line(pts, s));
            p.circle_stroke(pt(-5.5, 0.0), 1.8 * sc, s);
            p.circle_stroke(pt(5.5, 0.0), 1.8 * sc, s);
        }
        Icon::Study => {
            p.line_segment([pt(-6.0, -3.5), pt(6.0, -3.5)], s);
            p.line_segment([pt(-6.0, 0.0), pt(6.0, 0.0)], s);
            p.line_segment([pt(-6.0, 3.5), pt(6.0, 3.5)], s);
            p.circle_filled(pt(2.0, -3.5), 2.0 * sc, color);
            p.circle_filled(pt(-2.5, 0.0), 2.0 * sc, color);
            p.circle_filled(pt(3.0, 3.5), 2.0 * sc, color);
        }
        Icon::Results => {
            p.rect_stroke(
                Rect::from_min_max(pt(-5.5, 1.0), pt(-2.5, 5.5)),
                0.5 * sc,
                s,
                egui::StrokeKind::Middle,
            );
            p.rect_stroke(
                Rect::from_min_max(pt(-1.5, -2.5), pt(1.5, 5.5)),
                0.5 * sc,
                s,
                egui::StrokeKind::Middle,
            );
            p.rect_stroke(
                Rect::from_min_max(pt(2.5, -5.5), pt(5.5, 5.5)),
                0.5 * sc,
                s,
                egui::StrokeKind::Middle,
            );
        }
        Icon::Guardrail => {
            let pts = vec![pt(0.0, -5.5), pt(5.5, 4.5), pt(-5.5, 4.5), pt(0.0, -5.5)];
            p.add(Shape::line(pts, s));
            p.line_segment([pt(0.0, -2.0), pt(0.0, 1.2)], s);
            p.circle_filled(pt(0.0, 2.8), 1.0 * sc, color);
        }
        Icon::ThemeDark => {
            p.circle_stroke(c, 5.5 * sc, s);
            p.circle_filled(pt(2.2, -1.5), 3.0 * sc, color);
        }
        Icon::ThemeLight => {
            p.circle_stroke(c, 3.2 * sc, s);
            for (dx, dy) in [
                (0.0, -6.0),
                (0.0, 6.0),
                (-6.0, 0.0),
                (6.0, 0.0),
                (-4.2, -4.2),
                (4.2, -4.2),
                (-4.2, 4.2),
                (4.2, 4.2),
            ] {
                let v = Vec2::new(dx * sc, dy * sc);
                p.line_segment([c + v * 0.72, c + v], s);
            }
        }
        Icon::ChevronLeft => {
            p.line_segment([pt(2.0, -4.0), pt(-2.2, 0.0)], s);
            p.line_segment([pt(-2.2, 0.0), pt(2.0, 4.0)], s);
        }
        Icon::ChevronRight => {
            p.line_segment([pt(-2.0, -4.0), pt(2.2, 0.0)], s);
            p.line_segment([pt(2.2, 0.0), pt(-2.0, 4.0)], s);
        }
        Icon::ChevronDown => {
            p.line_segment([pt(-4.0, -2.0), pt(0.0, 2.2)], s);
            p.line_segment([pt(0.0, 2.2), pt(4.0, -2.0)], s);
        }
        Icon::Pin => {
            p.line_segment([pt(-3.0, -4.5), pt(3.0, -4.5)], s);
            p.line_segment([pt(-2.2, -4.5), pt(-2.2, -0.5)], s);
            p.line_segment([pt(2.2, -4.5), pt(2.2, -0.5)], s);
            p.line_segment([pt(-3.6, -0.5), pt(3.6, -0.5)], s);
            p.line_segment([pt(0.0, -0.5), pt(0.0, 5.2)], s);
        }
        Icon::Play => {
            p.add(Shape::convex_polygon(
                vec![pt(-3.0, -4.5), pt(4.8, 0.0), pt(-3.0, 4.5)],
                color,
                Stroke::NONE,
            ));
        }
        Icon::Script => {
            p.line_segment([pt(-2.5, -3.5), pt(-5.5, 0.0)], s);
            p.line_segment([pt(-5.5, 0.0), pt(-2.5, 3.5)], s);
            p.line_segment([pt(2.5, -3.5), pt(5.5, 0.0)], s);
            p.line_segment([pt(5.5, 0.0), pt(2.5, 3.5)], s);
            p.line_segment([pt(0.8, -4.0), pt(-0.8, 4.0)], s);
        }
        Icon::Help => {
            p.circle_stroke(c, 5.8 * sc, s);
            let q = vec![
                pt(-1.8, -2.2),
                pt(0.0, -3.4),
                pt(1.8, -2.2),
                pt(1.6, -0.8),
                pt(0.0, 0.2),
                pt(0.0, 1.4),
            ];
            p.add(Shape::line(q, s));
            p.circle_filled(pt(0.0, 3.3), 0.9 * sc, color);
        }
        Icon::Check => {
            p.line_segment([pt(-4.0, 0.4), pt(-1.2, 3.2)], s);
            p.line_segment([pt(-1.2, 3.2), pt(4.2, -3.0)], s);
        }
        Icon::Duplicate => {
            p.rect_stroke(
                Rect::from_min_max(pt(-4.8, -4.8), pt(1.5, 1.5)),
                1.0 * sc,
                s,
                egui::StrokeKind::Middle,
            );
            p.rect_stroke(
                Rect::from_min_max(pt(-1.5, -1.5), pt(4.8, 4.8)),
                1.0 * sc,
                s,
                egui::StrokeKind::Middle,
            );
        }
        Icon::EyeOff => {
            p.line_segment([pt(-5.2, 0.0), pt(0.0, -3.4)], s);
            p.line_segment([pt(0.0, -3.4), pt(5.2, 0.0)], s);
            p.line_segment([pt(-5.2, 0.0), pt(0.0, 3.4)], s);
            p.line_segment([pt(0.0, 3.4), pt(5.2, 0.0)], s);
            p.line_segment([pt(-4.5, 4.5), pt(4.5, -4.5)], s);
        }
        Icon::Trash => {
            p.line_segment([pt(-4.8, -3.2), pt(4.8, -3.2)], s);
            p.line_segment([pt(-1.8, -4.8), pt(1.8, -4.8)], s);
            p.rect_stroke(
                Rect::from_min_max(pt(-3.4, -3.2), pt(3.4, 4.8)),
                0.8 * sc,
                s,
                egui::StrokeKind::Middle,
            );
            p.line_segment([pt(-1.2, -1.2), pt(-1.2, 2.8)], s);
            p.line_segment([pt(1.2, -1.2), pt(1.2, 2.8)], s);
        }
        Icon::Copy => {
            p.rect_stroke(
                Rect::from_min_max(pt(-3.5, -2.5), pt(3.5, 4.8)),
                1.0 * sc,
                s,
                egui::StrokeKind::Middle,
            );
            p.rect_stroke(
                Rect::from_min_max(pt(-1.8, -4.8), pt(1.8, -2.5)),
                0.5 * sc,
                s,
                egui::StrokeKind::Middle,
            );
        }
        Icon::Fit => {
            for (sx, sy) in [(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
                p.line_segment([pt(sx * 4.8, sy * 2.0), pt(sx * 4.8, sy * 4.8)], s);
                p.line_segment([pt(sx * 4.8, sy * 4.8), pt(sx * 2.0, sy * 4.8)], s);
            }
        }
        Icon::Layers => {
            for dy in [-3.5_f32, 0.0, 3.5] {
                p.line_segment([pt(-5.2, dy), pt(0.0, dy - 1.6)], s);
                p.line_segment([pt(0.0, dy - 1.6), pt(5.2, dy)], s);
                p.line_segment([pt(5.2, dy), pt(0.0, dy + 1.6)], s);
                p.line_segment([pt(0.0, dy + 1.6), pt(-5.2, dy)], s);
            }
        }
        Icon::Slice => {
            p.rect_stroke(
                Rect::from_min_max(pt(-4.5, -4.5), pt(4.5, 4.5)),
                1.0 * sc,
                s,
                egui::StrokeKind::Middle,
            );
            p.line_segment([pt(-6.0, 0.0), pt(6.0, 0.0)], s);
        }
        Icon::Split => {
            p.rect_stroke(
                Rect::from_min_max(pt(-5.2, -4.2), pt(5.2, 4.2)),
                1.0 * sc,
                s,
                egui::StrokeKind::Middle,
            );
            p.line_segment([pt(0.0, -4.2), pt(0.0, 4.2)], s);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::theme;

    #[test]
    fn all_icons_paint_in_light_dark_and_high_contrast() {
        let ctx = egui::Context::default();
        for (dark, high) in [(false, false), (true, false), (true, true)] {
            theme::apply_look(
                &ctx,
                theme::Look {
                    dark,
                    high_contrast: high,
                    ..Default::default()
                },
            );
            let mut out = ctx.run_ui(Default::default(), |ui| {
                let col = theme::text(&ctx);
                for (i, icon) in Icon::ALL.iter().enumerate() {
                    let pos =
                        egui::pos2(24.0 + (i % 8) as f32 * 28.0, 24.0 + (i / 8) as f32 * 28.0);
                    paint_icon(ui, pos, 14.0, *icon, col);
                }
            });
            out.textures_delta.clear();
        }
    }
}
