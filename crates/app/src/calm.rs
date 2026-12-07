// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Calm Instrument Shell (Nyx v0.5):
//! - Decision Ledger & Model Readiness evaluation (`evaluate_readiness`)
//! - Physics/mesh guardrails & one-click forgiving fixes (`detect_guardrails`, `apply_guardrail_fix`)
//! - Forgiving draft region parking (`park_region`, `unpark_region`) backed by `MeshSettings::active_domains`
//! - Free-floating `fit-content` Overview card (`render_overview_card`)
//! - Detached 2B floating sub-card (`render_subcard`: Sweep, Guardrails, Convergence, RunCompare)
//! - Floating Viewport Display Layers HUD (`render_viewport_hud`)
//! - Geometric vector icon painter (`paint_rail_icon`, zero emoji)
//!
//! Zero `Color32` literals live here (ADR 88 / `tests/colour_literals.rs`); every colour comes from `theme`.

use crate::app::App;
use crate::feedback::SizeView;
use crate::fmt;
use crate::kit::{self, State};
use crate::shell::OpenWf;
use crate::state::Tab;
use crate::theme::{self, SectionTone};
use crate::wfview::Act;
use eframe::egui::{
    self, Align2, Color32, CornerRadius, Id, Margin, Pos2, RichText, Sense, Stroke, Vec2,
};
use nyx_engine::facade::store::runs::RunStatus;
use nyx_engine::validated::Validation;
use serde_json::{json, Value};

/// Which secondary panel floats beside the primary drawer in the 2B layered pattern.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[allow(dead_code)]
pub enum SubCard {
    Sweep,
    Guardrails,
    Convergence,
    RunCompare,
}

impl SubCard {
    pub fn title(self) -> &'static str {
        match self {
            SubCard::Sweep => "Parameter Sweep",
            SubCard::Guardrails => "Physics & Mesh Guardrails",
            SubCard::Convergence => "Mesh Convergence Check",
            SubCard::RunCompare => "Recent Runs & Compare",
        }
    }

    pub fn tone(self, has_blocking: bool) -> SectionTone {
        match self {
            SubCard::Sweep => SectionTone::Study,
            SubCard::Guardrails => {
                if has_blocking {
                    SectionTone::Blocking
                } else {
                    SectionTone::Warning
                }
            }
            SubCard::Convergence => SectionTone::Verification,
            SubCard::RunCompare => SectionTone::Materials,
        }
    }
}

/// Decision ledger row status matching Paper Spec `00a` / `F02`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DecisionState {
    Resolved,
    Uncertain,
    NeedsAttention,
    Optional,
}

impl DecisionState {
    pub fn glyph_state(self) -> State {
        match self {
            DecisionState::Resolved => State::Done,
            DecisionState::Uncertain => State::Waiting,
            DecisionState::NeedsAttention => State::Failed,
            DecisionState::Optional => State::Idle,
        }
    }
}

#[derive(Clone, Debug)]
pub struct DecisionItem {
    pub stage: Tab,
    pub label: String,
    pub detail: String,
    pub state: DecisionState,
}

#[derive(Clone, Debug)]
pub struct ModelReadiness {
    pub percent: u8,
    pub items: Vec<DecisionItem>,
    pub study_summary: String,
    pub mesh_summary: String,
    pub cost_summary: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GuardrailSeverity {
    Blocking,
    Warning,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GuardrailFix {
    SetSingularEdgesNone,
    DisableZCoarsen,
    CoarsenMesh,
    UnparkAll,
    OpenMaterials,
    OpenPhysics,
}

#[derive(Clone, Debug)]
pub struct Guardrail {
    pub id: &'static str,
    pub severity: GuardrailSeverity,
    pub title: String,
    pub detail: String,
    pub fix_label: &'static str,
    pub fix: GuardrailFix,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(dead_code)]
pub enum RailIcon {
    Overview,
    Geom,
    Physics,
    Study,
    Results,
    ThemeDark,
    ThemeLight,
    Guardrail,
}

/// Evaluates the live project, mesh, materials, boundaries, and convergence into a scannable Decision Ledger.
pub fn evaluate_readiness(app: &App, w: &OpenWf) -> ModelReadiness {
    let dim = app.geom_edit.dim;
    let n_features = app
        .geom_edit
        .features
        .iter()
        .filter(|f| !f.suppressed)
        .count();
    let n_params = app.geom_edit.params.len();
    let geom_err = app.feedback.problem.is_some() || app.geom_ui.error().is_some();

    let geom_state = if geom_err {
        DecisionState::NeedsAttention
    } else if app.doc.mesh.is_some() && !app.geometry_dirty {
        DecisionState::Resolved
    } else {
        DecisionState::Uncertain
    };
    let geom_detail = if geom_err {
        "Needs valid geometry".into()
    } else if let Some(m) = &app.doc.mesh {
        format!("{dim}D · {n_features} feat · {} cells", m.n_cells())
    } else {
        format!("{dim}D · {n_features} feat · {n_params} params (unmeshed)")
    };

    let total_regions = app.material_regions().len();
    let unassigned_mats = app.unassigned_material_count();
    let parked = parked_region_names(app, w);
    let mat_state = if total_regions == 0 {
        DecisionState::Uncertain
    } else if unassigned_mats > 0 && parked.is_empty() {
        DecisionState::NeedsAttention
    } else if !parked.is_empty() {
        DecisionState::Uncertain
    } else {
        DecisionState::Resolved
    };
    let mat_detail = if total_regions == 0 {
        "Build mesh to inspect regions".into()
    } else if !parked.is_empty() {
        format!(
            "{} assigned · {} parked",
            total_regions.saturating_sub(unassigned_mats),
            parked.len()
        )
    } else if unassigned_mats > 0 {
        format!("{unassigned_mats} of {total_regions} unassigned")
    } else {
        format!("{total_regions} of {total_regions} assigned")
    };

    let active_phys = app.active();
    let spec = active_phys
        .as_deref()
        .and_then(|id| app.engine.project().spec(id));
    let n_bcs = spec.map(|s| s.bcs.len()).unwrap_or(0);
    let phys_state = if active_phys.is_none() || !app.rule_errors.is_empty() {
        DecisionState::NeedsAttention
    } else if n_bcs == 0 && active_phys.as_deref() == Some("dfs") {
        DecisionState::Uncertain
    } else {
        DecisionState::Resolved
    };
    let phys_detail = match (active_phys.as_deref(), spec) {
        (Some(pid), Some(s)) => {
            if !app.rule_errors.is_empty() {
                format!("{} condition error(s)", app.rule_errors.len())
            } else {
                format!(
                    "{} · {n_bcs} condition(s)",
                    fmt::physics_sub_label(pid, &s.study.kind)
                )
            }
        }
        _ => "No active physics".into(),
    };

    let guardrails = detect_guardrails(app, w);
    let has_blocking = guardrails
        .iter()
        .any(|g| g.severity == GuardrailSeverity::Blocking);
    let has_warning = guardrails
        .iter()
        .any(|g| g.severity == GuardrailSeverity::Warning);
    let study_state = if has_blocking {
        DecisionState::NeedsAttention
    } else if has_warning || spec.is_none() {
        DecisionState::Uncertain
    } else {
        DecisionState::Resolved
    };
    let study_summary = match (active_phys.as_deref(), spec) {
        (Some(pid), Some(s)) => format!(
            "{} · P{}",
            fmt::human_study_name(pid, &s.study.kind),
            s.order
        ),
        _ => "No study configured".into(),
    };

    let has_sweep = w.sweep.shown || app.sweep.as_ref().is_some_and(|s| s.wf_id == w.id);
    let conv_state = match active_phys.as_deref().map(|p| app.validated_of(p).state) {
        Some(Validation::Checked) => DecisionState::Resolved,
        Some(Validation::NotAffordable) => DecisionState::Uncertain,
        _ => DecisionState::Optional,
    };
    let conv_detail = match conv_state {
        DecisionState::Resolved => "GCI / 2-grid verified".into(),
        DecisionState::Uncertain => "Refinement exceeds budget".into(),
        _ => {
            if has_sweep {
                "Sweep configured · Refine after solve".into()
            } else {
                "Optional · Verify after first solve".into()
            }
        }
    };

    let items = vec![
        DecisionItem {
            stage: Tab::Geometry,
            label: "Geometry & Mesh".into(),
            detail: geom_detail,
            state: geom_state,
        },
        DecisionItem {
            stage: Tab::Materials,
            label: "Materials".into(),
            detail: mat_detail,
            state: mat_state,
        },
        DecisionItem {
            stage: Tab::Physics,
            label: "Boundary conditions".into(),
            detail: phys_detail,
            state: phys_state,
        },
        DecisionItem {
            stage: Tab::Study,
            label: "Study & Guardrails".into(),
            detail: study_summary.clone(),
            state: study_state,
        },
        DecisionItem {
            stage: Tab::Study,
            label: "Verification / Sweep".into(),
            detail: conv_detail,
            state: conv_state,
        },
    ];

    let core = &items[..4];
    let score: f32 = core
        .iter()
        .map(|it| match it.state {
            DecisionState::Resolved => 1.0,
            DecisionState::Uncertain => 0.55,
            DecisionState::Optional => 0.8,
            DecisionState::NeedsAttention => 0.15,
        })
        .sum();
    let percent = ((score / core.len() as f32) * 100.0)
        .round()
        .clamp(0.0, 100.0) as u8;

    let units = crate::fmt::DisplayUnits::from_settings(
        &app.shell.settings().length_unit,
        &app.shell.settings().frequency_unit,
    );
    let mesh_summary = match &app.doc.mesh {
        Some(m) => format!(
            "{}D · {} cells · h {}",
            m.dim,
            m.n_cells(),
            fmt::length_with(app.mesh_edit.h, units.length)
        ),
        None => format!(
            "{}D · h {} (not built)",
            app.geom_edit.dim,
            fmt::length_with(app.mesh_edit.h, units.length)
        ),
    };
    let cost_summary = match &app.feedback.size {
        SizeView::Ready(p) => match &p.estimate {
            Some(e) => {
                let mem = fmt::si(e.bytes as f64, "B");
                match e.seconds {
                    Some(sec) => format!("~{} · ~{}", mem, fmt::seconds(sec)),
                    None => format!("~{mem} RAM"),
                }
            }
            None => format!("~{} trial cells", p.cells),
        },
        SizeView::Pending => "Estimating solve cost…".into(),
        SizeView::Slow(s) => format!("Trial paused ({})", fmt::seconds(*s)),
        SizeView::Refused(_) | SizeView::None => "Estimate after first 2 solves".into(),
    };

    ModelReadiness {
        percent,
        items,
        study_summary,
        mesh_summary,
        cost_summary,
    }
}

/// Returns region base names currently parked via `mesh_edit.active_domains`.
pub fn parked_region_names_app(app: &App) -> Vec<String> {
    let Some(active) = &app.mesh_edit.active_domains else {
        return vec![];
    };
    app.material_regions()
        .into_iter()
        .map(|(base, _)| base)
        .filter(|base| !active.iter().any(|a| a == base))
        .collect()
}

/// Union of parked region names across `app.mesh_edit.active_domains` and `w.parked_regions`.
pub fn parked_region_names(app: &App, w: &OpenWf) -> Vec<String> {
    let mut set: std::collections::BTreeSet<String> = w.parked_regions.iter().cloned().collect();
    for r in parked_region_names_app(app) {
        set.insert(r);
    }
    set.into_iter().collect()
}

/// Detects solver incompatibilities (`INC-03`), pre-flight RAM limits, 3D planar sheet hints, and parked regions from `App` alone.
pub fn detect_guardrails_app(app: &App) -> Vec<Guardrail> {
    detect_guardrails_inner(app, &parked_region_names_app(app))
}

/// Detects solver incompatibilities (`INC-03`), pre-flight RAM limits, 3D planar sheet hints, and parked regions.
pub fn detect_guardrails(app: &App, w: &OpenWf) -> Vec<Guardrail> {
    detect_guardrails_inner(app, &parked_region_names(app, w))
}

fn detect_guardrails_inner(app: &App, parked: &[String]) -> Vec<Guardrail> {
    let mut out = Vec::new();
    let active = app.active();
    let spec = active
        .as_deref()
        .and_then(|id| app.engine.project().spec(id));

    if let (Some(pid), Some(spec)) = (active.as_deref(), spec) {
        let se = app.mesh_edit.singular_edges.as_deref();
        if pid == "dfs" && spec.study.kind == "electrostatic" && se == Some("quarter_point") {
            let fb = spec
                .study
                .params
                .get("flux_bounds")
                .and_then(Value::as_str)
                .unwrap_or("none");
            let ps_amr = spec
                .study
                .params
                .get("adapt_passes")
                .and_then(Value::as_i64)
                .unwrap_or(1)
                > 1
                && spec
                    .study
                    .params
                    .get("adapt_estimator")
                    .and_then(Value::as_str)
                    == Some("prager_synge");
            if fb != "none" || ps_amr {
                out.push(Guardrail {
                    id: "INC-03",
                    severity: GuardrailSeverity::Blocking,
                    title: "INC-03 · Singular edges conflict with flux estimator".into(),
                    detail: "Prager-Synge / flux_bounds diverges in L² on quarter_point CurvedTets. Switch singular_edges to \"none\" before solving.".into(),
                    fix_label: "Set singular_edges = none",
                    fix: GuardrailFix::SetSingularEdgesNone,
                });
            }
        } else if pid == "ems" && spec.order >= 2 && se == Some("quarter_point") {
            out.push(Guardrail {
                id: "INC-03",
                severity: GuardrailSeverity::Warning,
                title: "INC-03 · Second-order curl elements + quarter_point rims".into(),
                detail: "3D sheet stack with order=2 recommends singular_edges=\"none\" for robust conditioning.".into(),
                fix_label: "Set singular_edges = none",
                fix: GuardrailFix::SetSingularEdgesNone,
            });
        }

        let v = app.validated_of(pid);
        if v.state == Validation::NotAffordable {
            out.push(Guardrail {
                id: "MEM-GATE",
                severity: GuardrailSeverity::Warning,
                title: "Pre-flight check · Fine grid exceeds memory budget".into(),
                detail: v.reason.clone(),
                fix_label: "Coarsen h by 1.35×",
                fix: GuardrailFix::CoarsenMesh,
            });
        }
    }

    if app.doc.dim() == 3 && app.mesh_edit.z_coarsen {
        out.push(Guardrail {
            id: "Z-COARSEN",
            severity: GuardrailSeverity::Warning,
            title: "Planar 3D stack · z_coarsen enabled".into(),
            detail: "Planar microwave/cQED stacks stay better conditioned with z_coarsen = false and explicit dz_min.".into(),
            fix_label: "Set z_coarsen = false",
            fix: GuardrailFix::DisableZCoarsen,
        });
    }

    if !parked.is_empty() {
        out.push(Guardrail {
            id: "PARKED",
            severity: GuardrailSeverity::Warning,
            title: format!("{} region(s) parked from mesh & solve", parked.len()),
            detail: format!(
                "Active domain filter excludes: {}. Restore when ready for the full stack.",
                parked.join(", ")
            ),
            fix_label: "Restore all regions",
            fix: GuardrailFix::UnparkAll,
        });
    }

    let unassigned = app.unassigned_material_count();
    if unassigned > 0 && parked.is_empty() {
        out.push(Guardrail {
            id: "MAT-MISSING",
            severity: GuardrailSeverity::Blocking,
            title: format!("{unassigned} region(s) missing material assignment"),
            detail: "Assign materials or park unused draft regions in Materials before computing."
                .into(),
            fix_label: "Open Materials",
            fix: GuardrailFix::OpenMaterials,
        });
    }

    if !app.rule_errors.is_empty() {
        out.push(Guardrail {
            id: "BC-RULE",
            severity: GuardrailSeverity::Blocking,
            title: format!(
                "{} boundary selector(s) failed to resolve",
                app.rule_errors.len()
            ),
            detail: "Inspect selectors or Pick on mesh in Conditions.".into(),
            fix_label: "Open Conditions",
            fix: GuardrailFix::OpenPhysics,
        });
    }

    out
}

/// Applies a one-click guardrail fix directly against `App` (usable when `OpenWf` is borrowed elsewhere).
pub fn apply_guardrail_fix_app(app: &mut App, fix: GuardrailFix) {
    match fix {
        GuardrailFix::SetSingularEdgesNone => {
            app.mesh_edit.singular_edges = Some("none".into());
            let _ = app.cmd("set_mesh", json!({ "singular_edges": "none" }));
            app.forget_validated();
            let ctx = app.ctx.clone();
            app.edits_changed(&ctx);
        }
        GuardrailFix::DisableZCoarsen => {
            app.mesh_edit.z_coarsen = false;
            let _ = app.cmd("set_mesh", json!({ "z_coarsen": false }));
            app.forget_validated();
            let ctx = app.ctx.clone();
            app.edits_changed(&ctx);
        }
        GuardrailFix::CoarsenMesh => {
            if app.mesh_edit.h.is_finite() && app.mesh_edit.h > 0.0 {
                app.mesh_edit.h *= 1.35;
                let _ = app.cmd("set_mesh", json!({ "h": app.mesh_edit.h }));
                app.forget_validated();
                let ctx = app.ctx.clone();
                app.edits_changed(&ctx);
            }
        }
        GuardrailFix::UnparkAll => {
            app.mesh_edit.active_domains = None;
            let _ = app.cmd("set_mesh", json!({ "active_domains": Value::Null }));
            app.forget_validated();
        }
        GuardrailFix::OpenMaterials => {
            app.tab = Tab::Materials;
            if let Some(w) = app.shell.current_mut() {
                w.tab = Tab::Materials;
                w.drawer_open = true;
                w.drawer_tucked = false;
            }
        }
        GuardrailFix::OpenPhysics => {
            app.tab = Tab::Physics;
            if let Some(w) = app.shell.current_mut() {
                w.tab = Tab::Physics;
                w.drawer_open = true;
                w.drawer_tucked = false;
            }
        }
    }
}

/// Applies a one-click guardrail fix directly against `App` and `OpenWf`.
pub fn apply_guardrail_fix(app: &mut App, w: &mut OpenWf, fix: GuardrailFix) {
    if matches!(fix, GuardrailFix::UnparkAll) {
        unpark_all_regions(app, w);
        return;
    }
    apply_guardrail_fix_app(app, fix);
    match fix {
        GuardrailFix::OpenMaterials => {
            w.tab = Tab::Materials;
            w.drawer_open = true;
            w.drawer_tucked = false;
        }
        GuardrailFix::OpenPhysics => {
            w.tab = Tab::Physics;
            w.drawer_open = true;
            w.drawer_tucked = false;
        }
        _ => {}
    }
}

/// Parks an unassigned region out of `MeshSettings::active_domains` directly on `App` (for `tabs.rs`).
pub fn park_region_app(app: &mut App, region: &str) -> bool {
    let currently_parked = parked_region_names_app(app);
    let regions: Vec<String> = app
        .material_regions()
        .into_iter()
        .map(|(base, _)| base)
        .collect();
    if !regions.iter().any(|r| r == region) {
        return false;
    }
    let remaining: Vec<String> = regions
        .into_iter()
        .filter(|r| r != region && !currently_parked.contains(r))
        .collect();
    if remaining.is_empty() {
        return false;
    }
    app.mesh_edit.active_domains = Some(remaining.clone());
    let _ = app.cmd("set_mesh", json!({ "active_domains": remaining }));
    app.forget_validated();
    true
}

/// Restores a previously parked region directly on `App` (for `tabs.rs`).
pub fn unpark_region_app(app: &mut App, region: &str) {
    let next_parked: Vec<String> = parked_region_names_app(app)
        .into_iter()
        .filter(|r| r != region)
        .collect();
    if next_parked.is_empty() {
        app.mesh_edit.active_domains = None;
        let _ = app.cmd("set_mesh", json!({ "active_domains": Value::Null }));
    } else {
        let remaining: Vec<String> = app
            .material_regions()
            .into_iter()
            .map(|(base, _)| base)
            .filter(|r| !next_parked.contains(r))
            .collect();
        app.mesh_edit.active_domains = (!remaining.is_empty()).then_some(remaining.clone());
        let _ = app.cmd(
            "set_mesh",
            json!({ "active_domains": app.mesh_edit.active_domains }),
        );
    }
    app.forget_validated();
}

/// Clears all parked regions and restores full-domain meshing (`active_domains = null`).
pub fn unpark_all_regions(app: &mut App, w: &mut OpenWf) {
    w.parked_regions.clear();
    apply_guardrail_fix_app(app, GuardrailFix::UnparkAll);
}

/// Draws a crisp vector icon for the 5-stage navigation rail (zero emoji glyphs).
#[allow(dead_code)]
pub fn paint_rail_icon(ui: &egui::Ui, c: Pos2, kind: RailIcon, color: Color32) {
    use crate::icons::{paint_icon, Icon};
    let icon = match kind {
        RailIcon::Overview => Icon::Overview,
        RailIcon::Geom => Icon::Geom,
        RailIcon::Physics => Icon::Physics,
        RailIcon::Study => Icon::Study,
        RailIcon::Results => Icon::Results,
        RailIcon::ThemeDark => Icon::ThemeDark,
        RailIcon::ThemeLight => Icon::ThemeLight,
        RailIcon::Guardrail => Icon::Guardrail,
    };
    paint_icon(ui, c, 13.5, icon, color);
}

/// Shared Decision Ledger & Model Overview body rendered inside Sidebar 3 `StageBay` (or legacy Overview card).
pub fn render_overview_body(
    ui: &mut egui::Ui,
    readiness: &ModelReadiness,
    allow_actions: bool,
    open_guardrails_in_bay: &mut bool,
    jump_tab: &mut Option<Tab>,
    dismiss: &mut bool,
    show_hide_btn: bool,
) {
    let ctx = ui.ctx().clone();
    kit::kv_row(ui, "Study", &readiness.study_summary);
    kit::kv_row(ui, "Mesh", &readiness.mesh_summary);
    kit::kv_row(ui, "Consequence", &readiness.cost_summary);
    ui.add_space(6.0);
    ui.separator();
    ui.add_space(4.0);
    ui.label(
        RichText::new("DECISION LEDGER")
            .size(11.0)
            .strong()
            .color(theme::muted(&ctx)),
    );
    ui.add_space(3.0);
    for item in &readiness.items {
        let row = ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 6.0;
            kit::glyph(ui, item.state.glyph_state());
            ui.label(
                RichText::new(&item.label)
                    .size(12.5)
                    .color(theme::text(&ctx)),
            );
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.add(
                    egui::Label::new(
                        RichText::new(&item.detail)
                            .size(11.5)
                            .color(theme::muted(&ctx)),
                    )
                    .truncate(),
                );
            });
        });
        let hit = ui
            .interact(
                row.response.rect,
                ui.make_persistent_id(("ov_row", &item.label)),
                Sense::click(),
            )
            .on_hover_cursor(egui::CursorIcon::PointingHand)
            .on_hover_text(format!("Jump to {}", item.stage.name()));
        if hit.has_focus() {
            kit::paint_dual_focus_ring(ui, row.response.rect, 6.0);
        }
        if hit.clicked() {
            *jump_tab = Some(item.stage);
        }
    }
    if allow_actions {
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            if show_hide_btn && kit::ghost(ui, "Hide Overview").clicked() {
                *dismiss = true;
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if kit::secondary_accent(ui, "Guardrails").clicked() {
                    *open_guardrails_in_bay = true;
                }
            });
        });
    }
}

/// Shared Guardrails list rendered inside Stage Bay (and legacy SubCard).
pub fn render_guardrails_body(
    ui: &mut egui::Ui,
    guardrails: &[Guardrail],
    locked: bool,
) -> Option<GuardrailFix> {
    let mut pending_fix = None;
    if guardrails.is_empty() {
        kit::status(ui, State::Done, "All solver & mesh guardrails clear.");
    } else {
        for g in guardrails {
            let gtone = if g.severity == GuardrailSeverity::Blocking {
                SectionTone::Blocking
            } else {
                SectionTone::Warning
            };
            let badge = if g.severity == GuardrailSeverity::Blocking {
                "Blocking"
            } else {
                "Advisory"
            };
            kit::shaded_section(ui, gtone, g.id, Some(badge), |ui| {
                ui.label(RichText::new(&g.title).strong().size(12.5));
                ui.label(kit::muted(ui, &g.detail).size(12.0));
                ui.add_space(4.0);
                if !locked && kit::secondary_accent(ui, g.fix_label).clicked() {
                    pending_fix = Some(g.fix);
                }
            });
            ui.add_space(6.0);
        }
    }
    pending_fix
}

/// Shared Mesh Convergence Check (GCI) body rendered inside Stage Bay (and legacy SubCard).
pub fn render_convergence_body(ui: &mut egui::Ui, app: &mut App, locked: bool) -> bool {
    let mut start_conv = false;
    let active = app.active().unwrap_or_default();
    let v = app.validated_of(&active);
    kit::status(
        ui,
        crate::activity::validation_state(v.state),
        crate::activity::validation_state(v.state).word(),
    );
    ui.label(kit::muted(ui, &v.reason).size(12.0));
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.label("Finer ×");
        crate::tabs::num_id(ui, "sub_conv_f", &mut app.conv_factor);
        ui.label("Tol");
        crate::tabs::num_id(ui, "sub_conv_tol", &mut app.conv_tol);
    });
    ui.horizontal(|ui| {
        ui.selectable_value(&mut app.conv_grids, 2, "2 grids");
        ui.selectable_value(&mut app.conv_grids, 3, "3 (GCI)");
    });
    ui.add_space(4.0);
    let can =
        app.job_kind != Some(crate::app::JobKind::Open) && v.state != Validation::NotAffordable;
    if ui
        .add_enabled(can && !locked, egui::Button::new("Run convergence check"))
        .clicked()
    {
        start_conv = true;
    }
    start_conv
}

/// Shared Recent Runs & Compare body rendered inside Stage Bay (and legacy SubCard).
pub fn render_run_compare_body(
    ui: &mut egui::Ui,
    app: &App,
    runs: &[nyx_engine::facade::store::runs::RunRecord],
    acts: &mut Vec<Act>,
) -> bool {
    let mut close = false;
    let ctx = ui.ctx().clone();
    let units = fmt::DisplayUnits::from_settings(
        &app.shell.settings().length_unit,
        &app.shell.settings().frequency_unit,
    );
    if runs.is_empty() {
        ui.label(
            kit::muted(
                ui,
                "No cached runs yet. Press Compute (F5) to create a baseline run.",
            )
            .size(12.5),
        );
    } else {
        for r in runs.iter().rev().take(6) {
            let ok = r.status == RunStatus::Ok;
            let short = r.id.split('_').next().unwrap_or(&r.id);
            let first_m = r
                .metrics
                .iter()
                .find(|(k, _)| !matches!(k.as_str(), "dofs" | "n_solutions" | "seconds"))
                .map(|(k, val)| {
                    format!(
                        "{}={}",
                        fmt::key_label(k),
                        fmt::metric_value_with(k, *val, units)
                    )
                })
                .unwrap_or_default();
            kit::card(ui, theme::raised(&ctx), theme::line(&ctx), 8, |ui| {
                ui.horizontal(|ui| {
                    kit::glyph(ui, if ok { State::Done } else { State::Failed });
                    ui.label(kit::mono(format!("{short} · v{}", r.version)).size(12.0));
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ok && ui.small_button("View").clicked() {
                            acts.push(Act::Field(r.id.clone()));
                        }
                    });
                });
                if !first_m.is_empty() {
                    ui.label(kit::mono(first_m).size(11.5).color(theme::muted(&ctx)));
                }
            });
            ui.add_space(4.0);
        }
        if kit::ghost(ui, "Open Runs & Plots table").clicked() {
            acts.push(Act::Sub(crate::shell::Sub::Runs));
            close = true;
        }
    }
    close
}

/// Free-floating `fit-content` Overview card (legacy fallback; primary v0.8 UI renders Overview inside Stage Bay).
#[allow(dead_code)]
pub fn render_overview_card(
    app: &mut App,
    ctx: &egui::Context,
    stage_rect: egui::Rect,
    w: &mut OpenWf,
    readiness: &ModelReadiness,
    acts: &mut Vec<Act>,
) {
    if !w.overview_open || stage_rect.width() < 280.0 || stage_rect.height() < 160.0 {
        return;
    }
    let card_w = 336.0_f32.min((stage_rect.width() - 24.0).max(240.0));
    let default_pos = Pos2::new(
        (stage_rect.left() + 14.0).max(66.0),
        stage_rect.top() + 14.0,
    );
    let mut pos = w.overview_pos.unwrap_or(default_pos);
    pos.x = pos.x.clamp(
        stage_rect.left() + 8.0,
        (stage_rect.right() - card_w - 8.0).max(stage_rect.left() + 8.0),
    );
    pos.y = pos.y.clamp(
        stage_rect.top() + 8.0,
        (stage_rect.bottom() - 120.0).max(stage_rect.top() + 8.0),
    );

    let pal = theme::section_palette(ctx, SectionTone::Neutral);
    let mut close = false;
    let mut reset_pos = false;
    let mut jump_tab: Option<Tab> = None;
    let mut hdr_drag_rect = egui::Rect::NOTHING;

    let area = egui::Area::new(Id::unique(("calm_overview_card", &w.id)))
        .order(egui::Order::Middle)
        .current_pos(pos)
        .sense(Sense::drag())
        .show(ctx, |ui| {
            egui::Frame::new()
                .fill(theme::card(ctx))
                .stroke(Stroke::new(1.0, pal.outline))
                .corner_radius(CornerRadius::same(14))
                .shadow(theme::shadow_soft(ctx))
                .inner_margin(Margin::ZERO)
                .show(ui, |ui| {
                    ui.set_width(card_w);
                    // Header band with drag grip + readiness pill + close
                    let mut close_left = f32::INFINITY;
                    let hdr = egui::Frame::new()
                        .fill(pal.header_bg)
                        .corner_radius(CornerRadius {
                            nw: 13,
                            ne: 13,
                            sw: 0,
                            se: 0,
                        })
                        .inner_margin(Margin {
                            left: 10,
                            right: 10,
                            top: 8,
                            bottom: 8,
                        })
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing.x = 6.0;
                                ui.label(RichText::new("⋮⋮").size(12.5).color(theme::muted(ctx)));
                                ui.label(
                                    RichText::new("Model Overview")
                                        .size(13.5)
                                        .strong()
                                        .color(pal.title_fg),
                                );
                                let pct_tone = if readiness.percent >= 85 {
                                    theme::success(ctx)
                                } else if readiness.percent >= 50 {
                                    theme::activity_text(ctx)
                                } else {
                                    theme::danger(ctx)
                                };
                                egui::Frame::new()
                                    .fill(theme::raised(ctx))
                                    .corner_radius(CornerRadius::same(10))
                                    .inner_margin(Margin::symmetric(7, 2))
                                    .show(ui, |ui| {
                                        ui.label(
                                            RichText::new(format!("{}% ready", readiness.percent))
                                                .monospace()
                                                .size(11.5)
                                                .color(pct_tone),
                                        );
                                    });
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| {
                                        let cr = ui
                                            .add(
                                                egui::Button::new(
                                                    RichText::new("×")
                                                        .size(14.0)
                                                        .color(theme::muted(ctx)),
                                                )
                                                .frame(false)
                                                .min_size(Vec2::splat(22.0)),
                                            )
                                            .on_hover_text("Dismiss Overview");
                                        close_left = cr.rect.left();
                                        if cr.clicked() {
                                            close = true;
                                        }
                                    },
                                );
                            });
                        });
                    let hr = hdr.response.rect;
                    ui.painter().rect_filled(
                        egui::Rect::from_min_max(hr.min, egui::pos2(hr.left() + 3.5, hr.bottom())),
                        CornerRadius {
                            nw: 12,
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
                    hdr_drag_rect = egui::Rect::from_min_max(
                        hr.min,
                        egui::pos2(
                            (close_left - 4.0).min(hr.right()).max(hr.left() + 40.0),
                            hr.bottom(),
                        ),
                    );
                    let hdr_hit = ui
                        .interact(
                            hdr_drag_rect,
                            Id::unique(("ov_hdr_drag", &w.id)),
                            Sense::click_and_drag(),
                        )
                        .on_hover_cursor(egui::CursorIcon::Grab)
                        .on_hover_text(
                            "Drag to move · double-click to reset · right-click for menu",
                        );
                    if hdr_hit.double_clicked() {
                        reset_pos = true;
                    }
                    hdr_hit.context_menu(|ui| {
                        if ui.button("Reset position").clicked() {
                            reset_pos = true;
                            ui.close();
                        }
                        if ui.button("Hide Overview").clicked() {
                            close = true;
                            ui.close();
                        }
                    });
                    if hdr_hit.dragged() {
                        let next = pos + hdr_hit.drag_delta();
                        w.overview_pos = Some(Pos2::new(
                            next.x.clamp(
                                stage_rect.left() + 8.0,
                                (stage_rect.right() - card_w - 8.0).max(stage_rect.left() + 8.0),
                            ),
                            next.y.clamp(
                                stage_rect.top() + 8.0,
                                (stage_rect.bottom() - 120.0).max(stage_rect.top() + 8.0),
                            ),
                        ));
                    }

                    egui::Frame::new()
                        .inner_margin(Margin::same(12))
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            let mut open_g = false;
                            render_overview_body(
                                ui,
                                readiness,
                                app.error.is_none() && w.load_error.is_none(),
                                &mut open_g,
                                &mut jump_tab,
                                &mut close,
                                true,
                            );
                            if open_g {
                                w.subcard = Some(SubCard::Guardrails);
                            }
                        });
                });
        });

    if area.response.dragged() {
        let base = w.overview_pos.unwrap_or(pos);
        let next = base + area.response.drag_delta();
        w.overview_pos = Some(Pos2::new(
            next.x.clamp(
                stage_rect.left() + 8.0,
                (stage_rect.right() - card_w - 8.0).max(stage_rect.left() + 8.0),
            ),
            next.y.clamp(
                stage_rect.top() + 8.0,
                (stage_rect.bottom() - 120.0).max(stage_rect.top() + 8.0),
            ),
        ));
    }
    if reset_pos {
        w.overview_pos = None;
    }
    if close {
        w.overview_open = false;
    }
    let _ = hdr_drag_rect;
    if let Some(tab) = jump_tab {
        w.tab = tab;
        w.drawer_open = true;
        w.drawer_tucked = false;
        acts.push(Act::Tab(tab));
    }
}

/// Renders the 2B detached floating sub-card next to the primary drawer (or tucked 34 px edge tab).
#[allow(dead_code)]
#[allow(clippy::too_many_arguments)]
pub fn render_subcard(
    app: &mut App,
    ctx: &egui::Context,
    anchor_pos: Pos2,
    max_h: f32,
    w: &mut OpenWf,
    guardrails: &[Guardrail],
    acts: &mut Vec<Act>,
    locked: bool,
) {
    let Some(kind) = w.subcard else { return };
    let screen = ctx.content_rect();
    let card_w = 308.0_f32.min((screen.right() - anchor_pos.x - 16.0).max(250.0));
    let default_x = anchor_pos.x.min((screen.right() - card_w - 10.0).max(66.0));
    let default_y = anchor_pos.y;
    let mut pos = w.subcard_pos.unwrap_or(Pos2::new(default_x, default_y));
    pos.x = pos
        .x
        .clamp(66.0, (screen.right() - card_w - 10.0).max(66.0));
    pos.y = pos.y.clamp(44.0, (screen.bottom() - 120.0).max(44.0));
    let has_blocking = guardrails
        .iter()
        .any(|g| g.severity == GuardrailSeverity::Blocking);
    let tone = kind.tone(has_blocking);
    let pal = theme::section_palette(ctx, tone);
    let mut close = false;
    let mut reset_pos = false;
    let mut pending_fix: Option<GuardrailFix> = None;
    let mut start_conv = false;

    let area = egui::Area::new(Id::unique(("calm_subcard", &w.id)))
        .order(egui::Order::Middle)
        .current_pos(pos)
        .sense(Sense::drag())
        .show(ctx, |ui| {
            ui.set_max_height(max_h.max(220.0));
            egui::Frame::new()
                .fill(theme::card(ctx))
                .stroke(Stroke::new(1.0, pal.outline))
                .corner_radius(CornerRadius::same(14))
                .shadow(theme::shadow_soft(ctx))
                .inner_margin(Margin::ZERO)
                .show(ui, |ui| {
                    ui.set_width(card_w);
                    let mut close_left = f32::INFINITY;
                    let hdr = egui::Frame::new()
                        .fill(pal.header_bg)
                        .corner_radius(CornerRadius {
                            nw: 13,
                            ne: 13,
                            sw: 0,
                            se: 0,
                        })
                        .inner_margin(Margin {
                            left: 10,
                            right: 10,
                            top: 8,
                            bottom: 8,
                        })
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.horizontal(|ui| {
                                ui.spacing_mut().item_spacing.x = 6.0;
                                ui.label(RichText::new("⋮⋮").size(12.5).color(theme::muted(ctx)));
                                ui.label(
                                    RichText::new(kind.title())
                                        .size(13.5)
                                        .strong()
                                        .color(pal.title_fg),
                                );
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| {
                                        let cr = ui.add(
                                            egui::Button::new(
                                                RichText::new("× Esc")
                                                    .size(11.5)
                                                    .color(theme::muted(ctx)),
                                            )
                                            .min_size(Vec2::new(42.0, 22.0)),
                                        );
                                        close_left = cr.rect.left();
                                        if cr.clicked() {
                                            close = true;
                                        }
                                    },
                                );
                            });
                        });
                    let hr = hdr.response.rect;
                    ui.painter().rect_filled(
                        egui::Rect::from_min_max(hr.min, egui::pos2(hr.left() + 3.5, hr.bottom())),
                        CornerRadius {
                            nw: 12,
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
                    let hdr_drag_rect = egui::Rect::from_min_max(
                        hr.min,
                        egui::pos2(
                            (close_left - 4.0).min(hr.right()).max(hr.left() + 40.0),
                            hr.bottom(),
                        ),
                    );
                    let hdr_hit = ui
                        .interact(
                            hdr_drag_rect,
                            Id::unique(("subcard_hdr_drag", &w.id)),
                            Sense::click_and_drag(),
                        )
                        .on_hover_cursor(egui::CursorIcon::Grab)
                        .on_hover_text(
                            "Drag to move · double-click to re-dock · right-click for menu",
                        );
                    if hdr_hit.double_clicked() {
                        reset_pos = true;
                    }
                    hdr_hit.context_menu(|ui| {
                        if ui.button("Re-dock beside drawer").clicked() {
                            reset_pos = true;
                            ui.close();
                        }
                        if ui.button("Close (Esc)").clicked() {
                            close = true;
                            ui.close();
                        }
                    });
                    if hdr_hit.dragged() {
                        let next = pos + hdr_hit.drag_delta();
                        w.subcard_pos = Some(Pos2::new(
                            next.x
                                .clamp(66.0, (screen.right() - card_w - 10.0).max(66.0)),
                            next.y.clamp(44.0, (screen.bottom() - 120.0).max(44.0)),
                        ));
                    }

                    egui::ScrollArea::vertical()
                        .id_salt(("calm_subcard_scroll", &w.id, kind))
                        .max_height((max_h - 54.0).max(160.0))
                        .auto_shrink([false, true])
                        .show(ui, |ui| {
                            egui::Frame::new()
                                .inner_margin(Margin::same(12))
                                .show(ui, |ui| {
                                    ui.set_width(ui.available_width());
                                    match kind {
                                        SubCard::Sweep => {
                                            ui.add_enabled_ui(!locked, |ui| {
                                                app.sweep_section(ui, w, acts);
                                            });
                                        }
                                        SubCard::Guardrails => {
                                            pending_fix =
                                                render_guardrails_body(ui, guardrails, locked);
                                        }
                                        SubCard::Convergence => {
                                            start_conv = render_convergence_body(ui, app, locked);
                                        }
                                        SubCard::RunCompare => {
                                            if render_run_compare_body(ui, app, &w.runs, acts) {
                                                close = true;
                                            }
                                        }
                                    }
                                });
                        });
                });
        });

    if area.response.dragged() {
        let base = w.subcard_pos.unwrap_or(pos);
        let next = base + area.response.drag_delta();
        w.subcard_pos = Some(Pos2::new(
            next.x
                .clamp(66.0, (screen.right() - card_w - 10.0).max(66.0)),
            next.y.clamp(44.0, (screen.bottom() - 120.0).max(44.0)),
        ));
    }
    if reset_pos {
        w.subcard_pos = None;
    }
    if let Some(fix) = pending_fix {
        apply_guardrail_fix(app, w, fix);
    }
    if start_conv {
        app.check_convergence();
    }
    if close {
        w.subcard = None;
    }
}

/// Floating bottom-center Display Layers HUD on the dark instrument viewport stage (`F03`, `F06`, `F08`).
pub fn render_viewport_hud(
    app: &mut App,
    ui: &mut egui::Ui,
    canvas_rect: egui::Rect,
    w: &mut OpenWf,
    acts: &mut Vec<Act>,
) {
    if canvas_rect.width() < 260.0 || canvas_rect.height() < 120.0 {
        return;
    }
    let ctx = ui.ctx().clone();
    let has_result = !app.results.is_empty();
    let map_lbl = app
        .current
        .and_then(|i| app.results.get(i))
        .and_then(|rv| rv.sols.get(rv.sol.min(rv.sols.len().saturating_sub(1))))
        .and_then(|s| {
            let idx = app.current.map(|i| app.results[i].field).unwrap_or(0);
            s.fields.get(idx).or_else(|| s.fields.first())
        })
        .map(|f| format!("{} Map", f.name))
        .unwrap_or_else(|| "Field Map".into());

    let hud_h = 34.0;
    let max_w = (canvas_rect.width() - 24.0).max(200.0);
    let pos = Pos2::new(canvas_rect.center().x, canvas_rect.bottom() - 12.0);
    let ok_runs = w.runs.iter().filter(|r| r.status == RunStatus::Ok).count();
    let is_3d = app.doc.dim() == 3
        || app
            .current
            .and_then(|i| app.results.get(i))
            .is_some_and(|rv| rv.result.dim == 3);
    let clip_active_now = if app.show_results {
        app.current
            .and_then(|i| app.results.get(i))
            .is_some_and(|rv| rv.clip_axis.is_some())
    } else {
        app.mesh_clip_axis.is_some()
    };

    if is_3d && app.slice_hud_open {
        let mut ax = if app.show_results {
            app.current
                .and_then(|i| app.results.get(i))
                .and_then(|rv| rv.clip_axis)
        } else {
            app.mesh_clip_axis
        };
        let mut off = if app.show_results {
            app.current
                .and_then(|i| app.results.get(i))
                .map_or(1.0, |rv| rv.clip_offset)
        } else {
            app.mesh_clip_offset
        };
        let mut inv = if app.show_results {
            app.current
                .and_then(|i| app.results.get(i))
                .is_some_and(|rv| rv.clip_invert)
        } else {
            app.mesh_clip_invert
        };
        egui::Area::new(Id::unique(("calm_slice_hud", &w.id)))
            .order(egui::Order::Foreground)
            .sense(Sense::click_and_drag())
            .anchor(
                Align2::CENTER_BOTTOM,
                [
                    pos.x - ctx.content_rect().center().x,
                    pos.y - 44.0 - ctx.content_rect().bottom(),
                ],
            )
            .show(&ctx, |ui| {
                ui.set_max_width(max_w);
                egui::Frame::new()
                    .fill(theme::hud_fill(&ctx))
                    .stroke(Stroke::new(1.0, theme::edge(&ctx)))
                    .corner_radius(CornerRadius::same(12))
                    .shadow(theme::shadow_soft(&ctx))
                    .inner_margin(Margin::symmetric(10, 6))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 6.0;
                            ui.weak("Slice");
                            for (opt, lbl) in [
                                (None, "Off"),
                                (Some(0u8), "X"),
                                (Some(1u8), "Y"),
                                (Some(2u8), "Z"),
                            ] {
                                if ui.selectable_label(ax == opt, lbl).clicked() {
                                    ax = opt;
                                }
                            }
                            if ax.is_some() {
                                ui.separator();
                                ui.spacing_mut().slider_width = 110.0;
                                ui.add(egui::Slider::new(&mut off, 0.0..=1.0).fixed_decimals(2));
                                ui.checkbox(&mut inv, "Flip");
                            }
                        });
                    });
            });
        if app.show_results {
            if let Some(i) = app.current {
                if let Some(rv) = app.results.get_mut(i) {
                    rv.clip_axis = ax;
                    rv.clip_offset = off;
                    rv.clip_invert = inv;
                }
            }
        } else {
            app.mesh_clip_axis = ax;
            app.mesh_clip_offset = off;
            app.mesh_clip_invert = inv;
        }
    }

    let active_clip_label = if is_3d && (app.slice_hud_open || clip_active_now) {
        let (ax, off) = if app.show_results {
            app.current
                .and_then(|i| app.results.get(i))
                .map_or((None, 0.5), |rv| (rv.clip_axis, rv.clip_offset))
        } else {
            (app.mesh_clip_axis, app.mesh_clip_offset)
        };
        let axis_name = match ax {
            Some(0) => "X",
            Some(1) => "Y",
            Some(2) => "Z",
            _ => "Plane",
        };
        Some(if ax.is_some() {
            format!("Slice {axis_name}={off:.2}")
        } else {
            "Slice View".into()
        })
    } else {
        None
    };

    egui::Area::new(Id::unique(("calm_vp_hud", &w.id)))
        .order(egui::Order::Middle)
        .anchor(
            Align2::CENTER_BOTTOM,
            [
                pos.x - ctx.content_rect().center().x,
                pos.y - ctx.content_rect().bottom(),
            ],
        )
        .show(&ctx, |ui| {
            ui.set_max_width(max_w);
            egui::Frame::new()
                .fill(theme::hud_fill(&ctx))
                .stroke(Stroke::new(1.0, theme::edge(&ctx)))
                .corner_radius(CornerRadius::same(14))
                .shadow(theme::shadow_soft(&ctx))
                .inner_margin(Margin::symmetric(8, 4))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = 4.0;
                        let mut any_deviation = false;
                        // Exception-Only Deviation Chips: appear only when non-default display overrides are active.
                        if !app.show_results && app.show_edges && w.sub == crate::shell::Sub::Main {
                            any_deviation = true;
                            let chip = kit::hud_toggle(ui, true, "Mesh Edges ×", hud_h - 6.0)
                                .on_hover_text("Mesh Edges active — click to return to Regions");
                            if chip.clicked() {
                                app.show_edges = false;
                            }
                        }
                        if has_result && app.show_results && w.sub == crate::shell::Sub::Main {
                            any_deviation = true;
                            let chip =
                                kit::hud_toggle(ui, true, format!("{map_lbl} ×"), hud_h - 6.0)
                                    .on_hover_text(
                                        "Solved field overlay active — click to return to Regions",
                                    );
                            if chip.clicked() {
                                app.show_results = false;
                            }
                        }
                        if !app.show_results && app.show_numbers {
                            any_deviation = true;
                            let chip = kit::hud_toggle(ui, true, "Labels ×", hud_h - 6.0)
                                .on_hover_text(
                                    "Boundary & region number labels active — click to hide",
                                );
                            if chip.clicked() {
                                app.show_numbers = false;
                            }
                        }
                        if let Some(slice_txt) = active_clip_label {
                            any_deviation = true;
                            let chip =
                                kit::hud_toggle(ui, true, format!("{slice_txt} ×"), hud_h - 6.0)
                                    .on_hover_text("3D section slice active — click to turn off");
                            if chip.clicked() {
                                app.slice_hud_open = false;
                                app.mesh_clip_axis = None;
                                if let Some(i) = app.current {
                                    if let Some(rv) = app.results.get_mut(i) {
                                        rv.clip_axis = None;
                                    }
                                }
                            }
                        }
                        if (has_result || !w.runs.is_empty()) && w.split_results {
                            any_deviation = true;
                            let chip = kit::hud_toggle(ui, true, "Split View ×", hud_h - 6.0)
                                .on_hover_text(
                                    "Split dispersion / sweep view active (Alt+S) — click to close",
                                );
                            if chip.clicked() {
                                w.split_results = false;
                            }
                        }
                        if any_deviation {
                            ui.separator();
                        }

                        let fit = kit::action_button(
                            ui,
                            &crate::commands::CMD_VIEW_FIT,
                            kit::ActionOpts {
                                show_label: true,
                                group: "hud",
                                min_height: Some(28.0),
                                ..Default::default()
                            },
                        );
                        crate::commands::record_landmark_focus(
                            &ctx,
                            crate::commands::Landmark::CanvasHud,
                            fit.response.id,
                        );
                        if fit.activated {
                            app.vp.fit_bbox = None;
                            app.vp.fit_token += 1;
                        }

                        let view_menu = ui.menu_button(RichText::new("View ▾").size(12.0), |ui| {
                            let reg_on = w.sub == crate::shell::Sub::Main
                                && !app.show_results
                                && !app.show_edges;
                            if ui.selectable_label(reg_on, "Regions").clicked() {
                                app.show_edges = false;
                                app.show_results = false;
                                w.sub = crate::shell::Sub::Main;
                                ui.close();
                            }
                            let mesh_on = w.sub == crate::shell::Sub::Main
                                && !app.show_results
                                && app.show_edges;
                            if ui.selectable_label(mesh_on, "Mesh Edges").clicked() {
                                app.show_edges = true;
                                app.show_results = false;
                                w.sub = crate::shell::Sub::Main;
                                ui.close();
                            }
                            let field_btn = ui.add_enabled(
                                has_result,
                                egui::Button::selectable(has_result && app.show_results, &map_lbl),
                            );
                            if field_btn
                                .on_disabled_hover_text("Compute first to display solved field map")
                                .clicked()
                            {
                                app.show_results = true;
                                w.sub = crate::shell::Sub::Main;
                                ui.close();
                            }
                            if !app.show_results
                                && ui
                                    .selectable_label(
                                        app.show_numbers,
                                        "Labels (regions & boundaries)",
                                    )
                                    .clicked()
                            {
                                app.show_numbers = !app.show_numbers;
                                ui.close();
                            }
                            if is_3d
                                && ui
                                    .selectable_label(
                                        app.slice_hud_open || clip_active_now,
                                        "Slice View (3D clip plane)",
                                    )
                                    .clicked()
                            {
                                app.slice_hud_open = !app.slice_hud_open;
                                ui.close();
                            }
                            if (has_result || !w.runs.is_empty())
                                && ui
                                    .selectable_label(w.split_results, "Split View (Alt+S)")
                                    .clicked()
                            {
                                w.split_results = !w.split_results;
                                ui.close();
                            }
                            if ok_runs > 0
                                && ui
                                    .selectable_label(
                                        w.sub == crate::shell::Sub::Runs,
                                        format!("Runs ({ok_runs}) · Alt+7"),
                                    )
                                    .clicked()
                            {
                                acts.push(Act::Sub(crate::shell::Sub::Runs));
                                ui.close();
                            }
                            ui.separator();
                            if ui.button("Fit View").clicked() {
                                app.vp.fit_bbox = None;
                                app.vp.fit_token += 1;
                                ui.close();
                            }
                            if ui.button("Zoom in").clicked() {
                                app.vp.zoom_by(1.25);
                                ui.close();
                            }
                            if ui.button("Zoom out").clicked() {
                                app.vp.zoom_by(0.8);
                                ui.close();
                            }
                            if app.vp.cam.is3d {
                                ui.separator();
                                ui.label(
                                    RichText::new("3D camera")
                                        .size(11.5)
                                        .color(theme::muted(&ctx)),
                                );
                                if ui.button("Isometric").clicked() {
                                    app.vp.set_view_preset(crate::viewport::ViewPreset::Iso);
                                    ui.close();
                                }
                                if ui.button("Top (XY)").clicked() {
                                    app.vp.set_view_preset(crate::viewport::ViewPreset::Top);
                                    ui.close();
                                }
                                if ui.button("Front (XZ)").clicked() {
                                    app.vp.set_view_preset(crate::viewport::ViewPreset::Front);
                                    ui.close();
                                }
                                if ui.button("Right (YZ)").clicked() {
                                    app.vp.set_view_preset(crate::viewport::ViewPreset::Right);
                                    ui.close();
                                }
                            }
                            ui.separator();
                            if ui.button("Toggle Light / Dark look").clicked() {
                                app.toggle_theme_mode(&ctx);
                                ui.close();
                            }
                        });
                        if view_menu.response.has_focus() {
                            kit::paint_dual_focus_ring(ui, view_menu.response.rect, 8.0);
                        }
                        crate::commands::record_rect(
                            &ctx,
                            crate::commands::CMD_VIEW_MENU.id,
                            "hud",
                            view_menu.response.rect,
                            None,
                        );
                        crate::commands::register_callout(
                            ui,
                            &crate::commands::CMD_VIEW_MENU,
                            &view_menu.response,
                            None,
                        );
                    });
                });
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn guardrails_detect_inc03_z_coarsen_and_parked_regions_and_apply_fixes() {
        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        a.new_project("ems", false, "Optical WG");
        a.mesh_edit.singular_edges = Some("quarter_point".into());
        if let Some(mut spec) = a.engine.project().spec("ems").cloned() {
            spec.order = 2;
            a.set_problem("ems", &spec);
        }
        let mut w = OpenWf::new("w1".into());
        w.parked_regions.insert("air".into());

        let g = detect_guardrails(&a, &w);
        assert!(g.iter().any(|x| x.id == "INC-03"));
        assert!(g.iter().any(|x| x.id == "PARKED"));

        apply_guardrail_fix(&mut a, &mut w, GuardrailFix::SetSingularEdgesNone);
        assert_eq!(a.mesh_edit.singular_edges.as_deref(), Some("none"));

        apply_guardrail_fix(&mut a, &mut w, GuardrailFix::UnparkAll);
        assert!(w.parked_regions.is_empty());
        assert!(a.mesh_edit.active_domains.is_none());
    }

    #[test]
    fn overview_and_subcard_render_cleanly_in_light_and_dark() {
        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        let mut w = OpenWf::new("w2".into());
        w.overview_open = true;
        w.subcard = Some(SubCard::Guardrails);
        let readiness = evaluate_readiness(&a, &w);
        assert!(!readiness.items.is_empty());

        for dark in [false, true] {
            theme::apply_mode(&ctx, dark);
            let mut acts = vec![];
            let guardrails = detect_guardrails(&a, &w);
            let mut out = ctx.run_ui(Default::default(), |ui| {
                let stage =
                    egui::Rect::from_min_size(Pos2::new(60.0, 48.0), Vec2::new(900.0, 620.0));
                render_overview_card(&mut a, ui.ctx(), stage, &mut w, &readiness, &mut acts);
                render_subcard(
                    &mut a,
                    ui.ctx(),
                    Pos2::new(400.0, 60.0),
                    500.0,
                    &mut w,
                    &guardrails,
                    &mut acts,
                    false,
                );
                render_viewport_hud(&mut a, ui, stage, &mut w, &mut acts);
            });
            out.textures_delta.clear();
        }
    }

    #[test]
    fn slice_hud_syncs_3d_mesh_clip_without_panicking() {
        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        a.new_project("ems", true, "3D");
        a.rebuild_mesh();
        a.slice_hud_open = true;
        a.mesh_clip_axis = Some(2);
        a.mesh_clip_offset = 0.5;
        let mut w = OpenWf::new("w3".into());
        let mut acts = vec![];
        let mut out = ctx.run_ui(Default::default(), |ui| {
            let stage = egui::Rect::from_min_size(Pos2::new(60.0, 48.0), Vec2::new(900.0, 620.0));
            render_viewport_hud(&mut a, ui, stage, &mut w, &mut acts);
        });
        out.textures_delta.clear();
        assert_eq!(a.mesh_clip_axis, Some(2));
        assert!((a.mesh_clip_offset - 0.5).abs() < 1e-6);
    }
}
