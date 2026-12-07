// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Single-source command registry, WCAG 1.4.13 callout controller, Vernier Legend Overlay (`F1`),
//! `Ctrl+K` Spatial Spotlight, and `F6` landmark navigation (Nyx v0.8).
//!
//! Zero `Color32` literals live here (`tests/it/colour_literals.rs`).

use crate::icons::Icon;
use crate::menu::Act as MenuAct;
use crate::theme;
use eframe::egui::{self, CornerRadius, Id, Margin, Order, Pos2, Rect, Sense, Stroke, Vec2};
use std::collections::{BTreeMap, HashMap};

#[derive(Clone, Copy, Debug)]
pub struct CommandSpec {
    pub id: &'static str,
    pub icon: Icon,
    pub label: &'static str,
    pub accessible_name: &'static str,
    pub shortcut: &'static str,
    pub consequence: &'static str,
    pub script_expr: &'static str,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Landmark {
    Header,
    Rail,
    Inspector,
    StageBay,
    CanvasHud,
    ScriptDock,
}

impl Landmark {
    pub const ORDER: [Landmark; 6] = [
        Landmark::Header,
        Landmark::Rail,
        Landmark::Inspector,
        Landmark::StageBay,
        Landmark::CanvasHud,
        Landmark::ScriptDock,
    ];
}

// Header & workflow bar commands
pub static CMD_UNDO: CommandSpec = CommandSpec {
    id: "edit_undo",
    icon: Icon::Undo,
    label: "Undo",
    accessible_name: "Undo model edit",
    shortcut: "Ctrl+Z",
    consequence: "Reverts the most recent geometry, material, or study change.",
    script_expr: "# Undo model edit (GUI history)",
};

pub static CMD_REDO: CommandSpec = CommandSpec {
    id: "edit_redo",
    icon: Icon::Redo,
    label: "Redo",
    accessible_name: "Redo model edit",
    shortcut: "Ctrl+Y",
    consequence: "Re-applies the previously undone model edit.",
    script_expr: "# Redo model edit (GUI history)",
};

pub static CMD_VERNIER: CommandSpec = CommandSpec {
    id: "help_vernier",
    icon: Icon::Help,
    label: "F1",
    accessible_name: "Toggle Vernier icon legend and shortcuts",
    shortcut: "F1",
    consequence: "Shows pixel-aligned labels and shortcuts beside every icon strip without reflow.",
    script_expr: "# Toggle Vernier Legend (F1)",
};

pub static CMD_SCRIPT: CommandSpec = CommandSpec {
    id: "view_script",
    icon: Icon::Script,
    label: "Script",
    accessible_name: "Toggle .nys script dock",
    shortcut: "Ctrl+Shift+R",
    consequence: "Opens or closes the right-hand .nys Python script editor alongside the canvas.",
    script_expr: "nyx.show_script_dock()",
};

pub static CMD_COMPUTE: CommandSpec = CommandSpec {
    id: "run_compute",
    icon: Icon::Play,
    label: "Compute",
    accessible_name: "Compute active physics study",
    shortcut: "F5",
    consequence: "Rebuilds the mesh if needed and runs the active physics solver.",
    script_expr: "nyx.solve()",
};

pub static CMD_CANCEL: CommandSpec = CommandSpec {
    id: "run_cancel",
    icon: Icon::Close,
    label: "Cancel",
    accessible_name: "Cancel running solve",
    shortcut: "Esc",
    consequence: "Requests a safe cancellation of the active solver job.",
    script_expr: "nyx.cancel()",
};

pub static CMD_TUCK: CommandSpec = CommandSpec {
    id: "view_tuck_drawer",
    icon: Icon::ChevronLeft,
    label: "Tuck",
    accessible_name: "Tuck specification drawer",
    shortcut: "Ctrl+B",
    consequence:
        "Collapses the specification column to a 34 px edge tab while keeping Stage Bay open.",
    script_expr: "# Tuck specification drawer (Ctrl+B)",
};

pub static CMD_EXPAND: CommandSpec = CommandSpec {
    id: "view_expand_drawer",
    icon: Icon::ChevronRight,
    label: "Expand",
    accessible_name: "Expand specification drawer",
    shortcut: "Ctrl+B",
    consequence: "Restores the full specification column.",
    script_expr: "# Expand specification drawer (Ctrl+B)",
};

// Navigation rail commands (`group = "rail"`)
pub static CMD_RAIL_OVERVIEW: CommandSpec = CommandSpec {
    id: "rail_overview",
    icon: Icon::Overview,
    label: "Overview",
    accessible_name: "Model Overview and Decision Ledger",
    shortcut: "Alt+O",
    consequence: "Opens readiness summary, cost estimate, and clickable stage jumps in Stage Bay.",
    script_expr: "nyx.summary()",
};

pub static CMD_RAIL_GEOM: CommandSpec = CommandSpec {
    id: "rail_geom",
    icon: Icon::Geom,
    label: "Geom",
    accessible_name: "Geometry, Mesh and Materials",
    shortcut: "Alt+1",
    consequence:
        "Switches specification to parametric geometry features, mesh sizing, and materials.",
    script_expr: "nyx.set_stage(\"geometry\")",
};

pub static CMD_RAIL_PHYSICS: CommandSpec = CommandSpec {
    id: "rail_physics",
    icon: Icon::Physics,
    label: "Physics",
    accessible_name: "Physics Options and Boundary Conditions",
    shortcut: "Alt+3",
    consequence: "Configures boundary selectors, ports, PML absorbers, and multiphysics couplings.",
    script_expr: "nyx.set_stage(\"physics\")",
};

pub static CMD_RAIL_STUDY: CommandSpec = CommandSpec {
    id: "rail_study",
    icon: Icon::Study,
    label: "Study",
    accessible_name: "Study Parameters, Sweep and Convergence",
    shortcut: "Alt+4",
    consequence: "Configures solver order, eigenvalue targets, parameter sweeps, and GCI checks.",
    script_expr: "nyx.set_stage(\"study\")",
};

pub static CMD_RAIL_RESULTS: CommandSpec = CommandSpec {
    id: "rail_results",
    icon: Icon::Results,
    label: "Results",
    accessible_name: "Results, Fields and Run Comparison",
    shortcut: "Alt+5",
    consequence:
        "Displays solved mode spectra, field maps, Brillouin/optomechanical analysis, and runs.",
    script_expr: "nyx.set_stage(\"results\")",
};

pub static CMD_RAIL_GUARDS: CommandSpec = CommandSpec {
    id: "rail_guards",
    icon: Icon::Guardrail,
    label: "Guardrails",
    accessible_name: "Physics and Mesh Guardrails",
    shortcut: "",
    consequence:
        "Inspects solver incompatibilities, memory gates, and parked regions in Stage Bay.",
    script_expr: "nyx.check_guardrails()",
};

pub static CMD_RAIL_THEME: CommandSpec = CommandSpec {
    id: "rail_theme",
    icon: Icon::ThemeDark,
    label: "Theme",
    accessible_name: "Toggle Light Editorial and Dark Look",
    shortcut: "Ctrl+Shift+L",
    consequence:
        "Switches window chrome appearance while keeping the dark instrument stage option intact.",
    script_expr: "# Toggle Light / Dark theme (Ctrl+Shift+L)",
};

pub static RAIL_SPECS: [&CommandSpec; 7] = [
    &CMD_RAIL_OVERVIEW,
    &CMD_RAIL_GEOM,
    &CMD_RAIL_PHYSICS,
    &CMD_RAIL_STUDY,
    &CMD_RAIL_RESULTS,
    &CMD_RAIL_GUARDS,
    &CMD_RAIL_THEME,
];

// Inspector stage bay triggers
pub static CMD_STAGE_SWEEP: CommandSpec = CommandSpec {
    id: "stage_sweep",
    icon: Icon::Study,
    label: "Sweep",
    accessible_name: "Parameter Sweep in Stage Bay",
    shortcut: "Alt+6",
    consequence:
        "Opens parameter sweep setup side-by-side in Stage Bay without covering the canvas.",
    script_expr: "nyx.sweep(...)",
};

pub static CMD_STAGE_GCI: CommandSpec = CommandSpec {
    id: "stage_gci",
    icon: Icon::Layers,
    label: "Convergence (GCI)",
    accessible_name: "Mesh Convergence Check (GCI)",
    shortcut: "",
    consequence: "Runs 2-grid or 3-grid Grid Convergence Index verification in Stage Bay.",
    script_expr: "nyx.convergence()",
};

pub static CMD_STAGE_COMPARE: CommandSpec = CommandSpec {
    id: "stage_compare",
    icon: Icon::Split,
    label: "Compare Runs",
    accessible_name: "Compare Recent Cached Runs",
    shortcut: "",
    consequence: "Lists recent cached runs in Stage Bay for quick field comparison.",
    script_expr: "nyx.list_runs()",
};

// Viewport HUD commands
#[allow(dead_code)]
pub static CMD_VIEW_REGIONS: CommandSpec = CommandSpec {
    id: "view_regions",
    icon: Icon::Layers,
    label: "Regions",
    accessible_name: "Display physical material regions",
    shortcut: "",
    consequence:
        "Shows opaque material regions on the specimen canvas; hides mesh lines and fields.",
    script_expr: "nyx.view(mode=\"regions\")",
};

#[allow(dead_code)]
pub static CMD_VIEW_MESH: CommandSpec = CommandSpec {
    id: "view_mesh",
    icon: Icon::Geom,
    label: "Mesh Edges",
    accessible_name: "Display finite-element mesh overlay",
    shortcut: "",
    consequence: "Overlays the finite-element triangulation or tetrahedral mesh on the geometry.",
    script_expr: "nyx.view(mesh=True)",
};

#[allow(dead_code)]
pub static CMD_VIEW_FIELD: CommandSpec = CommandSpec {
    id: "view_field",
    icon: Icon::Results,
    label: "Field Map",
    accessible_name: "Display solved field map",
    shortcut: "",
    consequence: "Plots the active solved scalar or vector field over the mesh.",
    script_expr: "nyx.view(field=True)",
};

#[allow(dead_code)]
pub static CMD_VIEW_LABELS: CommandSpec = CommandSpec {
    id: "view_labels",
    icon: Icon::Check,
    label: "Labels",
    accessible_name: "Toggle boundary and region number labels",
    shortcut: "",
    consequence: "Shows or hides numbered chips for regions and boundaries in the viewport.",
    script_expr: "nyx.view(labels=True)",
};

#[allow(dead_code)]
pub static CMD_VIEW_SLICE: CommandSpec = CommandSpec {
    id: "view_slice",
    icon: Icon::Slice,
    label: "Slice View",
    accessible_name: "Interactive 3D section clip plane",
    shortcut: "",
    consequence:
        "Visually clips 3D meshes or fields along X, Y, or Z; does not modify CAD geometry.",
    script_expr: "nyx.view.clip(axis=\"z\", offset=0.5)",
};

pub static CMD_VIEW_SPLIT: CommandSpec = CommandSpec {
    id: "view_split",
    icon: Icon::Split,
    label: "Split View",
    accessible_name: "Split viewport with live dispersion or sweep plot",
    shortcut: "Alt+S",
    consequence:
        "Places the viewport beside the dispersion / sweep plot without leaving the model.",
    script_expr: "# Toggle Split View (Alt+S)",
};

pub static CMD_VIEW_RUNS: CommandSpec = CommandSpec {
    id: "view_runs",
    icon: Icon::Results,
    label: "Runs",
    accessible_name: "Open Runs table and plots",
    shortcut: "Alt+7",
    consequence: "Opens the full run table, parametric scatter plots, and multi-run comparison.",
    script_expr: "nyx.show_runs()",
};

pub static CMD_VIEW_FIT: CommandSpec = CommandSpec {
    id: "view_fit",
    icon: Icon::Fit,
    label: "Fit View",
    accessible_name: "Fit specimen to viewport",
    shortcut: "",
    consequence: "Recenters and scales the camera so the whole model fits comfortably.",
    script_expr: "nyx.view.fit()",
};

pub static CMD_VIEW_MENU: CommandSpec = CommandSpec {
    id: "view_menu",
    icon: Icon::Overflow,
    label: "View",
    accessible_name: "Display layers, camera presets and slice controls",
    shortcut: "",
    consequence: "Opens local canvas menu for Regions, Mesh Edges, Labels, Slice View, Split View, and 3D camera.",
    script_expr: "nyx.view()",
};

pub static CMD_SETTINGS: CommandSpec = CommandSpec {
    id: "view_settings",
    icon: Icon::Settings,
    label: "Settings",
    accessible_name: "Workspace settings",
    shortcut: "Ctrl+,",
    consequence: "Opens display scale, contrast, control label density, and solver preferences.",
    script_expr: "# Open Settings",
};

/// Maps global Command Palette (`Ctrl+K`) items onto live on-screen control IDs for Spatial Spotlight.
pub fn by_menu_act(act: MenuAct) -> Option<&'static CommandSpec> {
    match act {
        MenuAct::Undo => Some(&CMD_UNDO),
        MenuAct::Redo => Some(&CMD_REDO),
        MenuAct::ScriptEditor => Some(&CMD_SCRIPT),
        MenuAct::Compute => Some(&CMD_COMPUTE),
        MenuAct::Stop => Some(&CMD_CANCEL),
        MenuAct::ToggleOverview => Some(&CMD_RAIL_OVERVIEW),
        MenuAct::ShowGeometry => Some(&CMD_RAIL_GEOM),
        MenuAct::ShowMaterials => Some(&CMD_RAIL_GEOM),
        MenuAct::ShowPhysics => Some(&CMD_RAIL_PHYSICS),
        MenuAct::ShowStudy => Some(&CMD_RAIL_STUDY),
        MenuAct::ShowSweep => Some(&CMD_STAGE_SWEEP),
        MenuAct::ShowResults => Some(&CMD_RAIL_RESULTS),
        MenuAct::ShowRuns => Some(&CMD_VIEW_RUNS),
        MenuAct::ToggleDrawerTuck => Some(&CMD_TUCK),
        MenuAct::ToggleSplitResults => Some(&CMD_VIEW_SPLIT),
        MenuAct::ToggleTheme => Some(&CMD_RAIL_THEME),
        MenuAct::CheckConvergence => Some(&CMD_STAGE_GCI),
        MenuAct::HelpShortcuts => Some(&CMD_VERNIER),
        MenuAct::Settings => Some(&CMD_SETTINGS),
        _ => None,
    }
}

#[derive(Clone, Debug)]
struct RecordedControl {
    rect: Rect,
    group: &'static str,
    status_note: Option<String>,
}

#[derive(Clone, Debug)]
struct CalloutCandidate {
    id: &'static str,
    trigger_rect: Rect,
    spec: &'static CommandSpec,
    disabled_reason: Option<String>,
    via_focus: bool,
}

#[derive(Clone, Debug, Default)]
struct RegistryState {
    pass_nr: u64,
    cur: HashMap<&'static str, RecordedControl>,
    prev: HashMap<&'static str, RecordedControl>,
    landmarks_cur: BTreeMap<Landmark, Id>,
    landmarks_prev: BTreeMap<Landmark, Id>,
    last_landmark: Option<Landmark>,
    vernier_open: bool,
    spotlight_id: Option<&'static str>,
    hover_candidate: Option<(&'static str, f64)>,
    last_callout_closed_at: Option<f64>,
    active_callout: Option<CalloutCandidate>,
    callout_rect: Option<Rect>,
    dismissed_id: Option<&'static str>,
}

fn state_id() -> Id {
    Id::unique("nyx_v08_commands_state")
}

fn with_state<R>(ctx: &egui::Context, f: impl FnOnce(&mut RegistryState) -> R) -> R {
    let id = state_id();
    let mut st = ctx
        .data(|d| d.get_temp::<RegistryState>(id))
        .unwrap_or_default();
    let res = f(&mut st);
    ctx.data_mut(|d| d.insert_temp(id, st));
    res
}

/// Starts a fresh per-frame command/rect pass cleanly so previous-frame rects remain queryable.
pub fn begin_frame(ctx: &egui::Context) {
    let pass = ctx.cumulative_pass_nr();
    with_state(ctx, |st| {
        if st.pass_nr != pass {
            st.pass_nr = pass;
            st.prev = std::mem::take(&mut st.cur);
            st.landmarks_prev = std::mem::take(&mut st.landmarks_cur);
            st.active_callout = None;
        }
    });
}

pub fn record_rect(
    ctx: &egui::Context,
    id: &'static str,
    group: &'static str,
    rect: Rect,
    status_note: Option<&str>,
) {
    with_state(ctx, |st| {
        st.cur.insert(
            id,
            RecordedControl {
                rect,
                group,
                status_note: status_note.map(str::to_string),
            },
        );
    });
}

#[allow(dead_code)]
pub fn prev_rect(ctx: &egui::Context, id: &'static str) -> Option<Rect> {
    with_state(ctx, |st| {
        st.cur.get(id).or_else(|| st.prev.get(id)).map(|c| c.rect)
    })
}

pub fn record_landmark_focus(ctx: &egui::Context, landmark: Landmark, focus_id: Id) {
    with_state(ctx, |st| {
        st.landmarks_cur.entry(landmark).or_insert(focus_id);
    });
}

/// Moves keyboard focus across top-level optical bench landmarks (`F6` / `Shift+F6`).
pub fn cycle_landmark(ctx: &egui::Context, reverse: bool) -> bool {
    let target = with_state(ctx, |st| {
        let mut avail: Vec<(Landmark, Id)> = Landmark::ORDER
            .iter()
            .filter_map(|&l| {
                st.landmarks_cur
                    .get(&l)
                    .or_else(|| st.landmarks_prev.get(&l))
                    .copied()
                    .map(|id| (l, id))
            })
            .collect();
        if avail.is_empty() {
            return None;
        }
        let focused = ctx.memory(|m| m.focused());
        let cur_idx = focused
            .and_then(|fid| avail.iter().position(|(_, id)| *id == fid))
            .or_else(|| {
                st.last_landmark
                    .and_then(|ll| avail.iter().position(|(l, _)| *l == ll))
            });
        let next_idx = match cur_idx {
            Some(i) => {
                if reverse {
                    (i + avail.len() - 1) % avail.len()
                } else {
                    (i + 1) % avail.len()
                }
            }
            None => 0,
        };
        let chosen = avail.swap_remove(next_idx);
        st.last_landmark = Some(chosen.0);
        Some(chosen.1)
    });
    if let Some(id) = target {
        ctx.memory_mut(|m| m.request_focus(id));
        true
    } else {
        false
    }
}

pub fn is_vernier_open(ctx: &egui::Context) -> bool {
    with_state(ctx, |st| st.vernier_open)
}

pub fn toggle_vernier(ctx: &egui::Context) {
    with_state(ctx, |st| {
        st.vernier_open = !st.vernier_open;
    });
}

pub fn close_vernier(ctx: &egui::Context) -> bool {
    with_state(ctx, |st| {
        if st.vernier_open {
            st.vernier_open = false;
            true
        } else {
            false
        }
    })
}

pub fn set_spotlight(ctx: &egui::Context, id: Option<&'static str>) {
    with_state(ctx, |st| {
        st.spotlight_id = id;
    });
}

pub fn has_active_callout(ctx: &egui::Context) -> bool {
    with_state(ctx, |st| st.active_callout.is_some() && !st.vernier_open)
}

pub fn dismiss_callout(ctx: &egui::Context) -> bool {
    with_state(ctx, |st| {
        if let Some(act) = st.active_callout.take() {
            st.dismissed_id = Some(act.id);
            st.hover_candidate = None;
            st.callout_rect = None;
            true
        } else {
            false
        }
    })
}

/// Registers a widget with the WCAG 1.4.13 singleton rich callout controller (hover dwell + keyboard focus).
pub fn register_callout(
    ui: &egui::Ui,
    spec: &'static CommandSpec,
    resp: &egui::Response,
    disabled_reason: Option<&str>,
) {
    let ctx = ui.ctx();
    let now = ctx.input(|i| i.time);
    let pointer_pos = ctx.input(|i| i.pointer.latest_pos());
    let kb_focused = theme::keyboard_nav(ctx) && resp.has_focus();
    let hovered = resp.hovered();

    with_state(ctx, |st| {
        let in_callout = st
            .callout_rect
            .is_some_and(|cr| pointer_pos.is_some_and(|p| cr.expand(8.0).contains(p)));
        let same_already = st.active_callout.as_ref().is_some_and(|c| c.id == spec.id);

        if st.dismissed_id == Some(spec.id) {
            if !hovered && !kb_focused && !in_callout {
                st.dismissed_id = None;
            }
            return;
        }

        if kb_focused {
            st.active_callout = Some(CalloutCandidate {
                id: spec.id,
                trigger_rect: resp.rect,
                spec,
                disabled_reason: disabled_reason.map(str::to_string),
                via_focus: true,
            });
            return;
        }

        if hovered || (same_already && in_callout) {
            let warm = st
                .last_callout_closed_at
                .is_some_and(|t_close| now - t_close <= 0.5)
                || same_already
                || in_callout;
            let ready = if warm {
                true
            } else {
                match st.hover_candidate {
                    Some((cid, t0)) if cid == spec.id => now - t0 >= 0.30,
                    _ => {
                        st.hover_candidate = Some((spec.id, now));
                        false
                    }
                }
            };
            if ready {
                st.active_callout = Some(CalloutCandidate {
                    id: spec.id,
                    trigger_rect: resp.rect,
                    spec,
                    disabled_reason: disabled_reason.map(str::to_string),
                    via_focus: false,
                });
            }
        } else if matches!(st.hover_candidate, Some((cid, _)) if cid == spec.id) {
            st.hover_candidate = None;
        }
    });
}

/// Renders the WCAG 1.4.13 rich hoverable & Esc-dismissible callout when active.
pub fn render_callout(ctx: &egui::Context) {
    let (candidate, vernier_on) = with_state(ctx, |st| {
        let now = ctx.input(|i| i.time);
        if st.active_callout.is_some() {
            st.last_callout_closed_at = Some(now);
        } else {
            st.callout_rect = None;
        }
        (st.active_callout.clone(), st.vernier_open)
    });
    if vernier_on {
        return;
    }
    let Some(cand) = candidate else {
        return;
    };

    let screen = ctx.content_rect();
    let card_w = 296.0_f32.min((screen.width() - 24.0).max(200.0));
    let est_h = if cand.disabled_reason.is_some() {
        136.0
    } else {
        118.0
    };
    let prefer_below = cand.trigger_rect.bottom() + est_h + 12.0 <= screen.bottom();
    let y = if prefer_below {
        (cand.trigger_rect.bottom() + 6.0).min(screen.bottom() - est_h - 8.0)
    } else {
        (cand.trigger_rect.top() - est_h - 6.0).max(screen.top() + 8.0)
    };
    let x = cand.trigger_rect.center().x.sub_clamped(
        card_w * 0.5,
        screen.left() + 8.0,
        screen.right() - card_w - 8.0,
    );

    let area = egui::Area::new(Id::unique("nyx_v08_callout"))
        .order(Order::Tooltip)
        .current_pos(Pos2::new(x, y))
        .sense(Sense::hover())
        .show(ctx, |ui| {
            ui.set_max_width(card_w);
            egui::Frame::new()
                .fill(theme::card(ctx))
                .stroke(Stroke::new(1.25, theme::accent(ctx)))
                .corner_radius(CornerRadius::same(10))
                .shadow(theme::shadow_soft(ctx))
                .inner_margin(Margin::same(10))
                .show(ui, |ui| {
                    ui.set_width(card_w - 20.0);
                    ui.horizontal(|ui| {
                        ui.label(
                            egui::RichText::new(cand.spec.accessible_name)
                                .size(12.5)
                                .strong()
                                .color(theme::text(ctx)),
                        );
                        if !cand.spec.shortcut.is_empty() {
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    egui::Frame::new()
                                        .fill(theme::raised(ctx))
                                        .stroke(Stroke::new(1.0, theme::line(ctx)))
                                        .corner_radius(CornerRadius::same(5))
                                        .inner_margin(Margin::symmetric(6, 2))
                                        .show(ui, |ui| {
                                            ui.label(
                                                egui::RichText::new(cand.spec.shortcut)
                                                    .monospace()
                                                    .size(11.0)
                                                    .color(theme::accent(ctx)),
                                            );
                                        });
                                },
                            );
                        }
                    });
                    if let Some(reason) = &cand.disabled_reason {
                        ui.add_space(4.0);
                        egui::Frame::new()
                            .fill(theme::warm(ctx))
                            .stroke(Stroke::new(1.0, theme::activity(ctx)))
                            .corner_radius(CornerRadius::same(6))
                            .inner_margin(Margin::symmetric(8, 5))
                            .show(ui, |ui| {
                                ui.set_width(ui.available_width());
                                ui.label(
                                    egui::RichText::new(format!("Unavailable: {reason}"))
                                        .size(11.5)
                                        .color(theme::activity_text(ctx)),
                                );
                            });
                    } else if !cand.spec.consequence.is_empty() {
                        ui.add_space(3.0);
                        ui.label(
                            egui::RichText::new(cand.spec.consequence)
                                .size(11.5)
                                .color(theme::muted(ctx)),
                        );
                    }
                    if !cand.spec.script_expr.is_empty() {
                        ui.add_space(5.0);
                        egui::Frame::new()
                            .fill(theme::page(ctx))
                            .stroke(Stroke::new(1.0, theme::line(ctx)))
                            .corner_radius(CornerRadius::same(6))
                            .inner_margin(Margin::symmetric(7, 4))
                            .show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    ui.label(
                                        egui::RichText::new(cand.spec.script_expr)
                                            .monospace()
                                            .size(10.5)
                                            .color(theme::accent(ctx)),
                                    );
                                    if !cand.via_focus {
                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                if ui
                                                    .small_button("Copy")
                                                    .on_hover_text("Copy .nys snippet")
                                                    .clicked()
                                                {
                                                    ctx.copy_text(cand.spec.script_expr.into());
                                                }
                                            },
                                        );
                                    }
                                });
                            });
                    }
                    ui.add_space(4.0);
                    ui.horizontal(|ui| {
                        ui.label(
                            egui::RichText::new("Hoverable · Esc dismisses")
                                .monospace()
                                .size(10.0)
                                .color(theme::muted(ctx)),
                        );
                    });
                });
        });

    with_state(ctx, |st| {
        st.callout_rect = Some(area.response.rect);
    });
}

/// Renders the Zero-Jitter Vernier Legend Overlay (`F1`) aligned pixel-for-pixel beside Sidebar 1 (`group == "rail"`).
pub fn render_vernier_legend(ctx: &egui::Context) {
    let (open, items) = with_state(ctx, |st| {
        if !st.vernier_open {
            return (false, Vec::new());
        }
        let mut rows = Vec::new();
        for spec in RAIL_SPECS {
            if let Some(rec) = st.cur.get(spec.id).or_else(|| st.prev.get(spec.id)) {
                if rec.group == "rail" {
                    rows.push((spec, rec.rect, rec.status_note.clone()));
                }
            }
        }
        (true, rows)
    });
    if !open || items.is_empty() {
        return;
    }

    let min_x = items
        .iter()
        .map(|(_, r, _)| r.right() + 6.0)
        .fold(64.0_f32, f32::max);
    let min_y = items
        .iter()
        .map(|(_, r, _)| r.top())
        .fold(f32::INFINITY, f32::min)
        .max(8.0);
    let max_y = items
        .iter()
        .map(|(_, r, _)| r.bottom())
        .fold(0.0_f32, f32::max)
        .min(ctx.content_rect().bottom() - 8.0);
    let card_w = 276.0_f32.min((ctx.content_rect().right() - min_x - 10.0).max(200.0));
    let card_rect = Rect::from_min_max(Pos2::new(min_x, min_y), Pos2::new(min_x + card_w, max_y));

    egui::Area::new(Id::unique("nyx_v08_vernier_legend"))
        .order(Order::Foreground)
        .current_pos(card_rect.min)
        .interactable(false)
        .show(ctx, |ui| {
            ui.set_min_size(card_rect.size());
            let painter = ui.painter();
            painter.rect(
                card_rect.expand(4.0),
                CornerRadius::same(12),
                theme::with_alpha(theme::card(ctx), 245),
                Stroke::new(1.5, theme::accent(ctx)),
                egui::StrokeKind::Outside,
            );
            for (spec, r, note) in &items {
                let row_rect = Rect::from_min_max(
                    Pos2::new(card_rect.left() + 4.0, r.top()),
                    Pos2::new(card_rect.right() - 4.0, r.bottom()),
                );
                painter.rect(
                    row_rect,
                    CornerRadius::same(8),
                    theme::page(ctx),
                    Stroke::new(1.0, theme::line(ctx)),
                    egui::StrokeKind::Inside,
                );
                let title_pos = Pos2::new(row_rect.left() + 10.0, row_rect.center().y - 7.0);
                painter.text(
                    title_pos,
                    egui::Align2::LEFT_CENTER,
                    spec.accessible_name,
                    egui::FontId::proportional(12.0),
                    theme::text(ctx),
                );
                if let Some(sub) = note.as_deref().filter(|s| !s.is_empty()) {
                    painter.text(
                        Pos2::new(row_rect.left() + 10.0, row_rect.center().y + 7.5),
                        egui::Align2::LEFT_CENTER,
                        sub,
                        egui::FontId::proportional(10.5),
                        theme::muted(ctx),
                    );
                }
                if !spec.shortcut.is_empty() {
                    painter.text(
                        Pos2::new(row_rect.right() - 8.0, row_rect.center().y),
                        egui::Align2::RIGHT_CENTER,
                        spec.shortcut,
                        egui::FontId::monospace(10.5),
                        theme::accent(ctx),
                    );
                }
            }
            let mid_y = (min_y + max_y) * 0.5;
            if max_y - min_y > 360.0 {
                let info_rect = Rect::from_center_size(
                    Pos2::new(card_rect.center().x, mid_y),
                    Vec2::new(card_w - 16.0, 48.0),
                );
                painter.rect(
                    info_rect,
                    CornerRadius::same(8),
                    theme::tint(ctx),
                    Stroke::new(1.0, theme::accent(ctx)),
                    egui::StrokeKind::Inside,
                );
                painter.text(
                    info_rect.center() - Vec2::new(0.0, 8.0),
                    egui::Align2::CENTER_CENTER,
                    "Vernier Legend Overlay (F1)",
                    egui::FontId::proportional(11.5),
                    theme::accent(ctx),
                );
                painter.text(
                    info_rect.center() + Vec2::new(0.0, 8.0),
                    egui::Align2::CENTER_CENTER,
                    "Zero reflow · Press F1 or Esc to close",
                    egui::FontId::monospace(10.0),
                    theme::text(ctx),
                );
            }
        });
}

/// Renders the `Ctrl+K` Spatial Spotlight beacon around whichever on-screen command is highlighted.
pub fn render_spotlight(ctx: &egui::Context) {
    let target = with_state(ctx, |st| {
        st.spotlight_id.and_then(|id| {
            st.cur
                .get(id)
                .or_else(|| st.prev.get(id))
                .map(|c| (id, c.rect))
        })
    });
    let Some((_id, rect)) = target else {
        return;
    };
    let ring = theme::spotlight_ring(ctx);
    let inner = theme::focus_ring_inner(ctx);
    let painter = ctx.layer_painter(egui::LayerId::new(
        Order::Foreground,
        Id::unique("nyx_v08_spotlight"),
    ));
    painter.rect_stroke(
        rect.expand(3.0),
        CornerRadius::same(10),
        Stroke::new(2.0, inner),
        egui::StrokeKind::Outside,
    );
    painter.rect_stroke(
        rect.expand(5.5),
        CornerRadius::same(12),
        Stroke::new(3.0, ring),
        egui::StrokeKind::Outside,
    );
}

trait SubClamped {
    fn sub_clamped(self, half: f32, min: f32, max: f32) -> f32;
}
impl SubClamped for f32 {
    fn sub_clamped(self, half: f32, min: f32, max: f32) -> f32 {
        (self - half).clamp(min, max.max(min))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vernier_legend_and_spotlight_render_without_panic() {
        let ctx = egui::Context::default();
        theme::apply(&ctx);
        toggle_vernier(&ctx);
        assert!(is_vernier_open(&ctx));

        let mut out = ctx.run_ui(Default::default(), |ui| {
            begin_frame(ui.ctx());
            for (i, spec) in RAIL_SPECS.iter().enumerate() {
                let y = 60.0 + i as f32 * 54.0;
                record_rect(
                    ui.ctx(),
                    spec.id,
                    "rail",
                    Rect::from_min_size(Pos2::new(6.0, y), Vec2::new(50.0, 48.0)),
                    Some("Ready"),
                );
            }
            set_spotlight(ui.ctx(), Some(CMD_RAIL_GEOM.id));
            render_vernier_legend(ui.ctx());
            render_spotlight(ui.ctx());
        });
        out.textures_delta.clear();

        assert!(close_vernier(&ctx));
        assert!(!is_vernier_open(&ctx));
    }

    #[test]
    fn f6_cycles_available_landmarks_in_order_and_reverse() {
        let ctx = egui::Context::default();
        theme::apply(&ctx);
        let h_id = Id::unique("lm_h");
        let r_id = Id::unique("lm_r");
        let s_id = Id::unique("lm_s");

        let mut out = ctx.run_ui(Default::default(), |ui| {
            begin_frame(ui.ctx());
            record_landmark_focus(ui.ctx(), Landmark::Header, h_id);
            record_landmark_focus(ui.ctx(), Landmark::Rail, r_id);
            record_landmark_focus(ui.ctx(), Landmark::StageBay, s_id);
        });
        out.textures_delta.clear();

        assert!(cycle_landmark(&ctx, false));
        assert_eq!(ctx.memory(|m| m.focused()), Some(h_id));
        assert!(cycle_landmark(&ctx, false));
        assert_eq!(ctx.memory(|m| m.focused()), Some(r_id));
        assert!(cycle_landmark(&ctx, true));
        assert_eq!(ctx.memory(|m| m.focused()), Some(h_id));
    }
}
