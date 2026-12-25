// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Inspector tabs (geometry, materials, physics, study, results, analysis) and the results panel. The Materials, Physics and Study tabs are
//! drawn from the descriptors of the physics (`forms`), so they are the same for every physics; every change is handed to the engine as a
//! command (`set_problem`, `set_mesh`, `add_condition`, ...).

use crate::app::App;
use crate::fmt::{self, DisplayUnits};
use crate::forms::{self, FormOptions};
use crate::kit;
use crate::regions::{self, Style};
use crate::state::*;
use crate::theme;
use eframe::egui::{self, Color32, DragValue, RichText, Ui};
use nyx_engine::facade::geom::model::{FeatureList, Model};
use nyx_engine::facade::physics::{Applies, MaterialAssign, ProblemSpec, PropDesc, PropKind};
use nyx_engine::{SweepAxis, SweepLayer};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

// ------------------------------------------------------------------ helpers

#[derive(Clone, Copy, PartialEq, Eq)]
enum StudyCategory {
    Eigenvalue,
    ScalarField,
    Driven,
}

fn classify_study(physics: &str, study_kind: &str) -> StudyCategory {
    match (physics, study_kind) {
        ("ems", "modes" | "cavity" | "axisymmetric_modes" | "bloch" | "nonlinear_modes") => {
            StudyCategory::Eigenvalue
        }
        ("ems", _) => StudyCategory::Driven,
        ("sms", "eigenfrequency" | "axisymmetric_eigenfrequency" | "modes") => {
            StudyCategory::Eigenvalue
        }
        ("sms", "driven") => StudyCategory::Driven,
        ("sms", _) => StudyCategory::ScalarField,
        ("dfs", _) => StudyCategory::ScalarField,
        _ if study_kind.contains("eigen") || matches!(study_kind, "modes" | "cavity" | "bloch") => {
            StudyCategory::Eigenvalue
        }
        _ if study_kind.contains("driven") || matches!(study_kind, "dgtd" | "fdtd" | "eme") => {
            StudyCategory::Driven
        }
        _ => StudyCategory::ScalarField,
    }
}

fn incompatible_bcs(
    physics: &str,
    study_kind: &str,
    bcs: &[nyx_engine::facade::physics::BcSpec],
) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    for (i, bc) in bcs.iter().enumerate() {
        let k = bc.kind.as_str();
        let bad_reason: Option<&'static str> = match physics {
            "dfs" => match study_kind {
                "electrostatic"
                    if !matches!(
                        k,
                        "potential"
                            | "ground"
                            | "surface_charge"
                            | "terminal"
                            | "open"
                            | "far_field"
                            | "infinite_element"
                    ) =>
                {
                    Some("only valid in conduction/thermal/magnetostatic studies")
                }
                "conduction"
                    if !matches!(k, "voltage" | "potential" | "ground" | "current_density") =>
                {
                    Some("only valid in electrostatic/thermal/magnetostatic studies")
                }
                "heat_stationary"
                    if !matches!(
                        k,
                        "temperature"
                            | "flux"
                            | "convection"
                            | "radiation"
                            | "far_field"
                            | "infinite_element"
                    ) =>
                {
                    Some("only valid in non-thermal studies")
                }
                "heat_transient"
                    if !matches!(k, "temperature" | "flux" | "convection" | "radiation") =>
                {
                    Some("not supported in transient heat transfer")
                }
                "magnetostatic"
                    if !matches!(
                        k,
                        "london_sheet"
                            | "current_terminal"
                            | "flux_loop"
                            | "ground"
                            | "far_field"
                            | "infinite_element"
                    ) =>
                {
                    Some("only valid in non-magnetostatic studies")
                }
                _ => None,
            },
            "sms" => match k {
                "load" | "infinite_element" if study_kind != "static" => {
                    Some("only supported in static elasticity")
                }
                "low_reflecting" | "periodic"
                    if !matches!(study_kind, "eigenfrequency" | "modes" | "driven") =>
                {
                    Some("not supported in static or axisymmetric eigenfrequency studies")
                }
                "pml" if study_kind == "static" => Some("requires a dynamic study"),
                "terminal" if study_kind != "driven" => Some("requires a driven study"),
                "conductor"
                    if bc.params.get("role").and_then(Value::as_str) == Some("terminal")
                        && study_kind != "driven" =>
                {
                    Some("conductor terminal role requires a driven study")
                }
                _ => None,
            },
            "ems" => match k {
                "periodic"
                    if !matches!(
                        study_kind,
                        "cavity" | "bloch" | "driven" | "nonlinear_driven" | "dgtd" | "fdtd"
                    ) =>
                {
                    Some("not supported by this electromagnetic study")
                }
                "lumped_jj" if !matches!(study_kind, "cavity" | "driven" | "dgtd") => {
                    Some("only supported in cavity, driven, or DGTD studies")
                }
                "lumped_port"
                    if !matches!(
                        study_kind,
                        "cavity" | "driven" | "nonlinear_driven" | "dgtd"
                    ) =>
                {
                    Some("only supported in cavity, driven, nonlinear driven, or DGTD studies")
                }
                "waveport"
                    if !matches!(
                        study_kind,
                        "driven" | "eme" | "nonlinear_driven" | "dgtd" | "fdtd"
                    ) =>
                {
                    Some("requires a driven, EME, DGTD, or FDTD study")
                }
                "diffraction_port"
                | "plane_wave"
                | "gaussian_beam"
                | "astigmatic_gaussian_beam"
                | "thin_lens_beam"
                | "dipole"
                    if !matches!(study_kind, "driven" | "dgtd" | "fdtd") =>
                {
                    Some("requires a driven or time-domain study")
                }
                _ => None,
            },
            _ => None,
        };
        if let Some(reason) = bad_reason {
            out.push((i, format!("Condition {} ({}): {}", i + 1, bc.kind, reason)));
        }
    }
    out
}

pub fn fmt_num(n: f64) -> String {
    if n == 0.0 {
        "0".into()
    } else if n.abs() >= 1e5 || n.abs() < 1e-3 {
        format!("{n:.5e}")
    } else {
        let s = format!("{n:.6}");
        let s = s.trim_end_matches('0').trim_end_matches('.');
        s.to_string()
    }
}

/// Parses a float or scientific-notation number, with optional SI unit suffixes (`nm`, `um`, `µm`, `mm`, `THz`, `GPa`, ...).
pub fn parse_si_f64(s: &str) -> Option<f64> {
    let norm = s.trim().replace(',', ".");
    let s = norm.trim();
    if s.is_empty() {
        return None;
    }
    if let Ok(v) = s.parse::<f64>() {
        return v.is_finite().then_some(v);
    }
    const UNITS: [(&str, i32); 18] = [
        ("THz", 12),
        ("GHz", 9),
        ("MHz", 6),
        ("kHz", 3),
        ("GPa", 9),
        ("MPa", 6),
        ("kPa", 3),
        ("fm", -15),
        ("pm", -12),
        ("nm", -9),
        ("um", -6),
        ("µm", -6),
        ("μm", -6),
        ("mm", -3),
        ("cm", -2),
        ("Hz", 0),
        ("Pa", 0),
        ("m", 0),
    ];
    for (unit, exp) in UNITS {
        if let Some(num) = s.strip_suffix(unit) {
            let num = num.trim();
            if let Ok(base) = num.parse::<f64>() {
                if base.is_finite() && !num.contains(['e', 'E']) {
                    return format!("{num}e{exp}")
                        .parse::<f64>()
                        .ok()
                        .filter(|v| v.is_finite());
                }
            }
        }
    }
    None
}

pub fn select_all_text(ctx: &egui::Context, id: egui::Id, text: &str) {
    let mut state = egui::text_edit::TextEditState::load(ctx, id).unwrap_or_default();
    state
        .cursor
        .set_char_range(Some(egui::text::CCursorRange::two(
            egui::text::CCursor::new(0),
            egui::text::CCursor::new(text.chars().count()),
        )));
    state.store(ctx, id);
}

pub fn select_all_on_focus_gain(ctx: &egui::Context, r: &egui::Response, text: &str) {
    let flag = r.id.with("just_focused");
    if r.gained_focus() {
        select_all_text(ctx, r.id, text);
        ctx.data_mut(|d| d.insert_temp(flag, true));
    } else if r.clicked() && ctx.data_mut(|d| d.get_temp::<bool>(flag).unwrap_or(false)) {
        select_all_text(ctx, r.id, text);
        ctx.data_mut(|d| d.remove::<bool>(flag));
    } else if !r.has_focus() {
        ctx.data_mut(|d| d.remove::<bool>(flag));
    }
}

fn num_with_id(ui: &mut Ui, id: egui::Id, v: &mut f64) -> egui::Response {
    let focused = ui.memory(|m| m.has_focus(id));
    let cached = if focused {
        ui.data_mut(|d| d.get_temp::<String>(id))
    } else {
        None
    };
    let mut text = cached.clone().unwrap_or_else(|| fmt_num(*v));
    if focused && cached.is_none() {
        select_all_text(ui.ctx(), id, &text);
    }
    let mut r = ui.add(
        egui::TextEdit::singleline(&mut text)
            .id(id)
            .min_size(egui::vec2(104.0, 28.0))
            .desired_width(116.0)
            .clip_text(false)
            .font(egui::TextStyle::Monospace),
    );
    select_all_on_focus_gain(ui.ctx(), &r, &text);
    if r.changed() || r.lost_focus() {
        if let Some(parsed) = parse_si_f64(&text) {
            if parsed != *v {
                *v = parsed;
                r.mark_changed();
            }
        }
    }
    if r.has_focus() {
        ui.data_mut(|d| d.insert_temp(id, text));
    } else if r.lost_focus() {
        ui.data_mut(|d| d.remove::<String>(id));
    }
    r
}

/// A single-click-focusable number field with a persistent ID: accepts scientific notation and SI unit suffixes (`220 nm`, `193.414 THz`).
pub fn num_id(
    ui: &mut Ui,
    salt: impl std::hash::Hash + std::fmt::Debug,
    v: &mut f64,
) -> egui::Response {
    let id = ui.make_persistent_id(salt);
    num_with_id(ui, id, v)
}

/// A number field: single-click and type (scientific notation and SI suffixes accepted).
#[allow(dead_code)]
pub fn num(ui: &mut Ui, v: &mut f64) -> egui::Response {
    let id = ui.next_auto_id();
    ui.skip_ahead_auto_ids(1);
    num_with_id(ui, id, v)
}

/// A plate `lx` wide (x) and `lz` high (z), one region `plate`: the geometry a person starts from.
fn plate(lx: f64, lz: f64) -> FeatureList {
    let mut m = Model::new_2d();
    let r = m.rect("plate_box", (0.0, 0.0), (lx, lz));
    m.overlay(&[("plate", r)]);
    m.list
}

/// Layers along the chosen sweep axis (`X`, `Y`, or `Z`) of a swept 2D or 3D model.
fn sweep_editor(
    ui: &mut Ui,
    sweep: &mut Option<Vec<SweepLayer>>,
    sweep_axis: &mut Option<SweepAxis>,
    units: DisplayUnits,
) {
    let mut on = sweep.is_some();
    if ui.checkbox(&mut on, "Sweep into 3D layers").changed() {
        *sweep = if on {
            Some(vec![SweepLayer {
                thickness: 0.1,
                n: 2,
                domain_offset: 0,
                fill: None,
                regions: None,
            }])
        } else {
            None
        };
    }
    if let Some(layers) = sweep {
        let cur_axis = sweep_axis.unwrap_or(SweepAxis::Y);
        ui.horizontal(|ui| {
            ui.label("axis");
            for (ax, label) in [
                (SweepAxis::X, "X"),
                (SweepAxis::Y, "Y"),
                (SweepAxis::Z, "Z"),
            ] {
                if ui.selectable_label(cur_axis == ax, label).clicked() {
                    *sweep_axis = if ax == SweepAxis::Y { None } else { Some(ax) };
                }
            }
        });
        let mut rm = None;
        for (i, l) in layers.iter_mut().enumerate() {
            ui.horizontal(|ui| {
                ui.label(format!("layer {}", i + 1));
                ui.label("thickness");
                num_id(ui, ("sweep_layer", i), &mut l.thickness);
                if l.thickness > 0.0 && l.thickness.is_finite() {
                    ui.weak(fmt::length_with(l.thickness, units.length));
                }
                ui.label("elements");
                ui.add(DragValue::new(&mut l.n).range(1..=200));
                ui.label("domain +");
                ui.add(DragValue::new(&mut l.domain_offset).range(0..=900));
                if ui.small_button("✕").clicked() {
                    rm = Some(i);
                }
            });
        }
        if let Some(i) = rm {
            if layers.len() > 1 {
                layers.remove(i);
            }
        }
        if ui.small_button("+ layer").clicked() {
            layers.push(SweepLayer {
                thickness: 0.1,
                n: 2,
                domain_offset: 0,
                fill: None,
                regions: None,
            });
        }
        let (min_end, max_end) = match cur_axis {
            SweepAxis::X => ("xmin", "xmax"),
            SweepAxis::Y => ("ymin", "ymax"),
            SweepAxis::Z => ("zmin", "zmax"),
        };
        ui.weak(format!(
            "The ends of the swept model along {} are the boundaries {min_end} and {max_end}.",
            cur_axis.name()
        ));
    }
}

/// Draws a 12×12 region swatch matching `regions::paint` (with diagonal hatch for Hatched/Pml styles).
fn paint_region_swatch(ui: &mut Ui, style: Style, mode: crate::tokens::Mode) {
    let (rect, _) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), egui::Sense::hover());
    let fill = regions::fill(style, mode);
    let p = ui.painter();
    p.rect_filled(rect, 2.5, fill);
    if matches!(style, Style::Hatched(_) | Style::Pml(_)) {
        let hatch_col = theme::with_alpha(theme::text(ui.ctx()), 140);
        p.line_segment(
            [rect.left_bottom(), rect.right_top()],
            egui::Stroke::new(1.0, hatch_col),
        );
        p.line_segment(
            [rect.left_center(), rect.center_top()],
            egui::Stroke::new(1.0, hatch_col),
        );
        p.line_segment(
            [rect.center_bottom(), rect.right_center()],
            egui::Stroke::new(1.0, hatch_col),
        );
    }
    p.rect_stroke(
        rect,
        2.5,
        egui::Stroke::new(1.0, theme::edge(ui.ctx())),
        egui::StrokeKind::Inside,
    );
}

/// Counts native mesh cells per domain label ID from `MeshedModel`.
fn native_cells_by_domain(model: &nyx_engine::MeshedModel) -> BTreeMap<i32, usize> {
    let mut counts: BTreeMap<i32, usize> = BTreeMap::new();
    match model.mesh().as_ref() {
        nyx_engine::facade::physics::Mesh::D2(cm) => {
            for &lab in &cm.label {
                *counts.entry(lab).or_insert(0) += 1;
            }
        }
        nyx_engine::facade::physics::Mesh::D3(cm) => {
            for &lab in &cm.label {
                *counts.entry(lab).or_insert(0) += 1;
            }
        }
    }
    counts
}

/// Friendly display name for a material stem (e.g. `"silica"` -> `"Fused silica"`, `"nbn_sc"` -> `"NbN (SC)"`).
pub(crate) fn friendly_material_name(stem: &str) -> String {
    match stem {
        "silica" => "Fused silica".into(),
        "silica_4k" => "Fused silica (4 K)".into(),
        "silica_thermal_box" => "Silica thermal BOX".into(),
        "silicon" => "Silicon".into(),
        "silicon_4k" => "Silicon (4 K)".into(),
        "silicon_mcskimin" => "Silicon (McSkimin)".into(),
        "silicon_palik" => "Silicon (Palik)".into(),
        "silicon_salzberg" => "Silicon (Salzberg)".into(),
        "silicon_nitride" => "Silicon nitride".into(),
        "silicon_nitride_pecvd" => "Silicon nitride (PECVD)".into(),
        "silicon_nitride_philipp" => "Silicon nitride (Philipp)".into(),
        "aluminum_nitride" => "Aluminum nitride".into(),
        "aluminum_nitride_piezomumps" => "AlN (PiezoMUMPs)".into(),
        "scaln_30" => "Sc₀.₃Al₀.₇N".into(),
        "lithium_niobate" => "Lithium niobate".into(),
        "lithium_niobate_4k" => "Lithium niobate (4 K)".into(),
        "lithium_niobate_mgo" => "MgO:Lithium niobate".into(),
        "gallium_arsenide" => "Gallium arsenide".into(),
        "gallium_arsenide_papatryfonos" => "GaAs (Papatryfonos)".into(),
        "quartz_alpha" => "α-Quartz".into(),
        "polysilicon_polymumps" => "Polysilicon (PolyMUMPs)".into(),
        "nbn" => "NbN".into(),
        "nbn_sc" => "NbN (superconducting)".into(),
        "niobium" => "Niobium".into(),
        "niobium_sc" => "Niobium (superconducting)".into(),
        "niobium_titanium_nitride_sc" => "NbTiN (superconducting)".into(),
        "titanium_nitride_sc" => "TiN (superconducting)".into(),
        "tantalum_alpha_sc" => "α-Tantalum (superconducting)".into(),
        "beta_tin_sc" => "β-Tin (superconducting)".into(),
        "aluminium_sc_emft" => "Aluminium (SC EMFT)".into(),
        "granular_aluminium" => "Granular aluminium".into(),
        "granular_aluminium_sc" => "Granular Al (superconducting)".into(),
        _ => {
            let clean = stem.replace('_', " ");
            let mut chars = clean.chars();
            match chars.next() {
                Some(c) => c.to_uppercase().collect::<String>() + chars.as_str(),
                None => stem.to_string(),
            }
        }
    }
}

pub(crate) const MAT_GROUPS: [&str; 7] = [
    "Dielectrics",
    "Metals",
    "Semiconductors",
    "Piezo",
    "Superconductors",
    "Thermal & Fluids",
    "Custom",
];

pub(crate) fn classify_material_group(entry: &Value) -> &'static str {
    if entry["in_project"] == true {
        return "Custom";
    }
    let kind = entry["kind"].as_str().unwrap_or("");
    if entry["superconducting"] == true || kind == "superconductor" {
        return "Superconductors";
    }
    if entry["piezoelectric"] == true {
        return "Piezo";
    }
    if kind == "metal" {
        return "Metals";
    }
    if kind == "semiconductor" {
        return "Semiconductors";
    }
    if kind == "fluid" || kind == "gas" {
        return "Thermal & Fluids";
    }
    if entry["dielectric"] == true
        || entry["optical"] == true
        || matches!(kind, "amorphous" | "crystalline" | "dielectric")
    {
        return "Dielectrics";
    }
    if entry["thermal"] == true {
        return "Thermal & Fluids";
    }
    if entry["electrical"] == true {
        return "Metals";
    }
    "Custom"
}

pub(crate) fn material_flag_preview(entry: &Value) -> String {
    let mut tags = Vec::new();
    if entry["optical"] == true {
        tags.push("optical");
    }
    if entry["dielectric"] == true {
        tags.push("dielectric");
    } else if entry["electrical"] == true {
        tags.push("electrical");
    }
    if entry["elastic"].as_bool() == Some(true) || entry["elastic"].is_object() {
        tags.push("elastic");
    }
    if entry["thermal"] == true {
        tags.push("thermal");
    }
    if entry["superconducting"] == true {
        tags.push("SC");
    }
    if entry["piezoelectric"] == true {
        tags.push("piezo");
    }
    if entry["nonlinear"] == true {
        tags.push("nonlinear");
    }
    tags.join(" · ")
}

#[derive(Clone, Debug)]
pub(crate) struct MaterialCatalogItem {
    pub name: String,
    pub display_name: String,
    pub group: &'static str,
    pub preview: String,
    pub description: String,
}

pub(crate) fn build_material_catalog(engine: &nyx_engine::Engine) -> Vec<MaterialCatalogItem> {
    let raw_val = engine.list_materials_resilient().0;
    let mut entries: Vec<MaterialCatalogItem> = raw_val
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|m| {
                    let name = m["name"].as_str()?.to_string();
                    let display = friendly_material_name(&name);
                    Some(MaterialCatalogItem {
                        group: classify_material_group(m),
                        preview: material_flag_preview(m),
                        description: m["description"].as_str().unwrap_or("").to_string(),
                        name,
                        display_name: display,
                    })
                })
                .collect()
        })
        .unwrap_or_default();
    entries.sort_by_key(|a| a.display_name.to_lowercase());
    entries
}

pub(crate) fn resolve_material_key(regions: &[(String, String)], name: &str) -> String {
    let clean = name.trim_end_matches('*');
    regions
        .iter()
        .find(|(b, _)| b == clean)
        .map(|(_, k)| k.clone())
        .unwrap_or_else(|| clean.to_string())
}

pub(crate) fn bc_compatibility_reason(
    physics: &str,
    study_kind: &str,
    dim: usize,
    bc_kind: &str,
) -> Option<&'static str> {
    match physics {
        "dfs" => match bc_kind {
            "open" if dim != 3 => Some("Requires 3D"),
            "open" if study_kind != "electrostatic" => Some("Electrostatics only"),
            "potential" if !matches!(study_kind, "electrostatic" | "conduction") => {
                Some("Electrostatics / conduction only")
            }
            "ground" if !matches!(study_kind, "electrostatic" | "conduction" | "magnetostatic") => {
                Some("Not used in heat studies")
            }
            "surface_charge" | "terminal" if study_kind != "electrostatic" => {
                Some("Electrostatics only")
            }
            "voltage" | "current_density" if study_kind != "conduction" => Some("Conduction only"),
            "far_field" | "infinite_element"
                if !matches!(
                    study_kind,
                    "electrostatic" | "heat_stationary" | "magnetostatic"
                ) =>
            {
                Some("Static only")
            }
            "temperature" | "flux" | "convection" | "radiation"
                if !matches!(study_kind, "heat_stationary" | "heat_transient") =>
            {
                Some("Heat transfer only")
            }
            "london_sheet" | "current_terminal" | "flux_loop" if study_kind != "magnetostatic" => {
                Some("Magnetostatics only")
            }
            _ => None,
        },
        "sms" => match bc_kind {
            "load" | "infinite_element" | "surface_charge" if study_kind != "static" => {
                Some("Static only")
            }
            "low_reflecting" | "periodic"
                if !matches!(study_kind, "eigenfrequency" | "modes" | "driven") =>
            {
                Some("Dynamic / Floquet only")
            }
            "pml" if study_kind == "static" => Some("Requires dynamic study"),
            "terminal" if study_kind != "driven" => Some("Driven study only"),
            _ => None,
        },
        "ems" => match bc_kind {
            "periodic"
                if !matches!(
                    study_kind,
                    "cavity" | "bloch" | "driven" | "nonlinear_driven" | "dgtd" | "fdtd"
                ) =>
            {
                Some("Cavity / Bloch / driven only")
            }
            "lumped_jj" if dim != 3 => Some("Requires 3D"),
            "lumped_jj" if !matches!(study_kind, "cavity" | "driven" | "dgtd") => {
                Some("Cavity / driven / DGTD only")
            }
            "lumped_port" if dim != 3 => Some("Requires 3D"),
            "lumped_port"
                if !matches!(
                    study_kind,
                    "cavity" | "driven" | "nonlinear_driven" | "dgtd"
                ) =>
            {
                Some("Cavity / driven / DGTD only")
            }
            "waveport" if dim != 3 => Some("Requires 3D"),
            "waveport"
                if !matches!(
                    study_kind,
                    "driven" | "eme" | "nonlinear_driven" | "dgtd" | "fdtd"
                ) =>
            {
                Some("Driven / EME / TD only")
            }
            "diffraction_port" if dim != 3 => Some("Requires 3D"),
            "diffraction_port" if !matches!(study_kind, "driven" | "dgtd" | "fdtd") => {
                Some("Driven / TD only")
            }
            "plane_wave"
            | "gaussian_beam"
            | "astigmatic_gaussian_beam"
            | "thin_lens_beam"
            | "dipole"
                if !matches!(study_kind, "driven" | "dgtd" | "fdtd") =>
            {
                Some("Driven / TD only")
            }
            _ => None,
        },
        _ => None,
    }
}

fn pml_hidden_fields(params: &Value, dim: usize) -> Vec<&'static str> {
    let coord = params
        .get("coord")
        .and_then(Value::as_str)
        .unwrap_or("auto");
    let has_cyl_sph = params
        .get("r_in")
        .and_then(Value::as_f64)
        .is_some_and(|v| v > 0.0)
        || params
            .get("r_thickness")
            .and_then(Value::as_f64)
            .is_some_and(|v| v > 0.0)
        || params
            .get("axial")
            .and_then(Value::as_str)
            .is_some_and(|s| s != "off");
    let eff_coord = if coord == "auto" {
        if has_cyl_sph {
            "cylindrical"
        } else {
            "cartesian"
        }
    } else {
        coord
    };
    let mut hidden = Vec::new();
    match eff_coord {
        "cartesian" => {
            hidden.extend([
                "center",
                "axis",
                "r_in",
                "r_thickness",
                "radial_on",
                "axial",
                "z_in",
                "z_thickness",
                "thickness",
            ]);
        }
        "cylindrical" => {
            hidden.extend(["x", "y", "z", "bounds_lo", "bounds_hi", "thickness"]);
        }
        "spherical" => {
            hidden.extend([
                "x",
                "y",
                "z",
                "bounds_lo",
                "bounds_hi",
                "axis",
                "r_thickness",
                "radial_on",
                "axial",
                "z_in",
                "z_thickness",
            ]);
        }
        _ => {}
    }
    if dim == 2 && !hidden.contains(&"y") {
        hidden.push("y");
    }
    let profile = params
        .get("profile")
        .and_then(Value::as_str)
        .unwrap_or("kappa_polynomial");
    if profile == "kappa_polynomial" {
        hidden.push("curvature");
    } else if profile == "rational" {
        hidden.push("kappa_max");
    }
    let auto_scale = params
        .get("auto_scale")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    if !auto_scale {
        hidden.push("target_reflection");
    }
    hidden
}

fn human_coupling_role(role: &str) -> &str {
    match role {
        "temperature" => "temperature field",
        "heat_source" => "heat source",
        "potential" => "electric potential",
        "electric_field" => "electric field",
        "magnetic_field" => "magnetic field",
        "optical_field" => "optical electric field",
        "strain" => "mechanical strain",
        _ => role,
    }
}

fn study_display_name(physics: &str, s: &nyx_engine::facade::physics::StudyDesc) -> String {
    match (physics, s.kind.as_str()) {
        ("dfs", "magnetostatic") => "Magnetostatics".into(),
        ("sms", "driven") => "Piezoelectric sweep (Y/Z/S)".into(),
        _ => fmt::human_study_name(physics, &s.kind),
    }
}

fn is_prop_needed_for_study(physics: &str, study_kind: &str, p: &PropDesc) -> bool {
    if p.needed_by.is_empty() || p.needed_by.iter().any(|s| s == study_kind) {
        return true;
    }
    physics == "sms"
        && matches!(p.name.as_str(), "rho" | "eta")
        && matches!(
            study_kind,
            "eigenfrequency" | "axisymmetric_eigenfrequency" | "modes" | "driven"
        )
}

fn convergence_summary_card(ui: &mut Ui, passed: bool, worst_relative: f64, detail: &str) {
    let ctx = ui.ctx().clone();
    let (state, title, col) = if passed {
        (
            kit::State::Checked,
            "Convergence check: Passed",
            theme::success(&ctx),
        )
    } else {
        (
            kit::State::Waiting,
            "Convergence check: Not converged",
            theme::activity_text(&ctx),
        )
    };
    kit::card(
        ui,
        if passed {
            theme::raised(&ctx)
        } else {
            theme::warm(&ctx)
        },
        col,
        8,
        |ui| {
            ui.horizontal_wrapped(|ui| {
                kit::glyph(ui, state);
                ui.label(RichText::new(title).strong().color(col));
                ui.weak(format!("worst relative {:.2e}", worst_relative));
            });
            if !detail.is_empty() {
                ui.weak(detail);
            }
        },
    );
}

fn format_clean_tick(v: f64) -> String {
    if !v.is_finite() {
        return String::new();
    }
    if v.abs() < 1e-12 {
        return "0".into();
    }
    if v.abs() >= 1e6 || v.abs() < 1e-3 {
        format!("{v:.3e}")
    } else {
        let s = format!("{v:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn is_internal_json_scalar(name: &str, v: &nyx_engine::facade::physics::Scalar) -> bool {
    let low = name.to_ascii_lowercase().replace('_', " ");
    if matches!(
        low.as_str(),
        "tls metadata"
            | "capacitance matrix"
            | "inductance matrix"
            | "circuit rom"
            | "driven port matrix"
            | "electrostatic amr indicators"
            | "field frame"
    ) {
        return true;
    }
    matches!(v, nyx_engine::facade::physics::Scalar::Text(t) if {
        let tr = t.trim_start();
        tr.starts_with('{') || tr.starts_with('[')
    })
}

fn format_result_scalar(name: &str, x: f64, units: DisplayUnits) -> String {
    let low = name.to_ascii_lowercase();
    if (low.contains("share") || low.contains("fraction")) && (0.0..=1.0).contains(&x) {
        return fmt::share_pct(x);
    }
    if let Some(open) = name.rfind('(') {
        if let Some(close) = name[open + 1..].find(')') {
            let unit = name[open + 1..open + 1 + close].trim();
            if unit == "Hz" {
                return fmt::freq_with(x, units.frequency);
            }
            if unit == "m" {
                return fmt::length_with(x, units.length);
            }
            if !unit.is_empty() && !unit.contains(';') {
                return fmt::si(x, unit);
            }
        }
    }
    fmt::metric_value_with(name, x, units)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
enum FreqInputMode {
    Wavelength,
    #[default]
    Frequency,
    PhotonEnergy,
}

/// The key a material is stored under for a region: the name, or `name*` when the geometry cut absorbing pieces `name.pml_*` out of it, so
/// that one assignment covers the region and its layers.
fn material_key(base: &str, all: &[(i32, String)]) -> String {
    if all
        .iter()
        .any(|(_, n)| n.strip_prefix(base).is_some_and(|r| r.starts_with('.')))
    {
        format!("{base}*")
    } else {
        base.to_string()
    }
}

impl App {
    // ------------------------------------------------------------------ inspector

    pub fn inspector(&mut self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            for t in Tab::ALL {
                if t == Tab::Results && self.results.is_empty() {
                    continue;
                }
                if t == Tab::Analysis && !self.has_analysis() {
                    continue;
                }
                if ui
                    .selectable_label(self.tab == t, RichText::new(t.name()).strong())
                    .clicked()
                {
                    self.tab = t;
                    if t != Tab::Physics {
                        self.picking = None;
                    }
                }
            }
        });
        ui.separator();
        egui::ScrollArea::vertical()
            .auto_shrink([false, false])
            .show(ui, |ui| match self.tab {
                Tab::Geometry => self.tab_geometry(ui),
                Tab::Materials => self.tab_materials(ui),
                Tab::Physics => self.tab_physics(ui),
                Tab::Study => self.tab_study(ui),
                Tab::Results => self.tab_results(ui),
                Tab::Analysis => self.tab_analysis(ui),
            });
    }

    /// The heading of a tab: the classic window needs it; in the window of the shell the row of tabs above names the tab already (ADR 124).
    fn tab_heading(&self, ui: &mut Ui, text: &str) {
        if !self.shell.active() {
            ui.heading(text);
        }
    }

    /// One inspector tab on its own: the workflow view lays the six tabs out in its three sections.
    pub fn inspector_tab(&mut self, ui: &mut Ui, t: Tab) {
        match t {
            Tab::Geometry => self.tab_geometry(ui),
            Tab::Materials => self.tab_materials(ui),
            Tab::Physics => self.tab_physics(ui),
            Tab::Study => self.tab_study(ui),
            Tab::Results => self.tab_results(ui),
            Tab::Analysis => self.tab_analysis(ui),
        }
    }

    fn display_units(&self) -> DisplayUnits {
        let s = self.shell.settings();
        DisplayUnits::from_settings(&s.length_unit, &s.frequency_unit)
    }

    pub(crate) fn cached_geom_eval(&self) -> crate::app::GeomEvalCache {
        {
            let cache = self.geom_eval_cache.borrow();
            if let Some(c) = cache.as_ref().filter(|c| c.geom == self.geom_edit) {
                return c.clone();
            }
        }
        #[cfg(test)]
        self.geom_eval_count.set(self.geom_eval_count.get() + 1);
        let ev = nyx_engine::facade::geomdrive::evaluate(&self.geom_edit).ok();
        let eval_ok = ev.is_some();
        let min_x = ev.as_ref().map(|e| e.bounds().lo[0]);
        let domains: Vec<(i32, String)> = ev
            .as_ref()
            .and_then(|e| e.label_map().ok())
            .map(|lm| {
                lm.domains
                    .into_iter()
                    .filter(|d| {
                        matches!(
                            d.kind,
                            nyx_engine::facade::geom::model::RegionKind::Material
                                | nyx_engine::facade::geom::model::RegionKind::Pml
                        )
                    })
                    .map(|d| (d.id, d.name))
                    .collect()
            })
            .unwrap_or_default();
        let mut regions: Vec<(String, String)> = Vec::new();
        for (_, n) in &domains {
            let base = n.split('.').next().unwrap_or(n).to_string();
            if !regions.iter().any(|(b, _)| *b == base) {
                let key = material_key(&base, &domains);
                regions.push((base, key));
            }
        }
        let entry = crate::app::GeomEvalCache {
            geom: self.geom_edit.clone(),
            domains,
            regions,
            min_x,
            eval_ok,
        };
        *self.geom_eval_cache.borrow_mut() = Some(entry.clone());
        entry
    }

    pub(crate) fn cached_geom_min_x(&self) -> Option<f64> {
        self.cached_geom_eval().min_x
    }

    /// All evaluated (id, name) region domains in the current geometry, falling back to `self.domain_names`.
    pub(crate) fn all_domain_entries(&self) -> Vec<(i32, String)> {
        let cached = self.cached_geom_eval();
        if !cached.domains.is_empty() {
            cached.domains
        } else {
            self.domain_names.clone()
        }
    }

    // ------------------------------------------------------------------ geometry

    fn tab_geometry(&mut self, ui: &mut Ui) {
        self.tab_heading(ui, "Geometry");
        let units = self.display_units();
        let active_phys = self.active();
        let is_dfs = active_phys.as_deref() == Some("dfs");
        let mut g = self.geom_edit.clone();
        let mut m = self.mesh_edit.clone();
        let dim_badge = format!("{}D", g.dim);
        let region_mats: BTreeMap<String, String> = active_phys
            .as_deref()
            .and_then(|p| self.engine.project().spec(p))
            .map(|spec| {
                self.material_regions()
                    .into_iter()
                    .filter_map(|(base, key)| {
                        spec.materials
                            .get(&key)
                            .or_else(|| spec.materials.get(&base))
                            .map(|ma| {
                                let lbl = match ma {
                                    MaterialAssign::Named(n)
                                    | MaterialAssign::Oriented { material: n, .. } => n.clone(),
                                    MaterialAssign::Override { material, .. } => {
                                        format!("{material} (modified)")
                                    }
                                    MaterialAssign::Props(_) | MaterialAssign::PropsTensor(_) => {
                                        "Custom".into()
                                    }
                                };
                                (base, lbl)
                            })
                    })
                    .collect()
            })
            .unwrap_or_default();
        let active_mat_reg = match &self.active_picker().open {
            Some(crate::picker::PickerKind::Material {
                target_region: Some(tr),
                ..
            }) => Some(tr.trim_end_matches('*').to_string()),
            _ => None,
        };
        let mut geom_ext = crate::geomui::GeomUiExt {
            region_materials: Some(&region_mats),
            active_material_region: active_mat_reg.as_deref(),
            open_add_feature: false,
            open_material_region: None,
            renames: Vec::new(),
        };

        // ---- Shape section
        kit::shaded_section(
            ui,
            theme::SectionTone::Geometry,
            "Geometry & Parameters",
            Some(&dim_badge),
            |ui| {
                ui.horizontal(|ui| {
                ui.label(RichText::new("Shape").strong());
                ui.menu_button("ⓘ", |ui| {
                    ui.set_max_width(320.0);
                    ui.add(
                        egui::Label::new(
                            "Axes: x lateral, y the direction of propagation, z the surface normal (right-handed). A 2D cross-section is drawn in x-z with y pointing into the page; crystal orientations, constraint and load components and the names of result fields use x, y, z.",
                        )
                        .wrap(),
                    );
                })
                .response
                .on_hover_text("Coordinate axes & conventions");
            });

                let replace_confirm_id = egui::Id::unique("geom_replace_confirm");
                if g.features.is_empty() {
                    ui.horizontal(|ui| {
                        ui.label("Start from");
                        if ui.button("plate (2D)").clicked() {
                            g = plate(1.0, 0.5);
                            m.h = 0.05;
                            m.sweep = None;
                            m.sweep_axis = None;
                        }
                        if ui.button("block (plate swept along y)").clicked() {
                            g = plate(1.0, 0.5);
                            m.h = 0.1;
                            m.sweep = Some(vec![SweepLayer {
                                thickness: 1.0,
                                n: 8,
                                domain_offset: 0,
                                fill: None,
                                regions: None,
                            }]);
                            m.sweep_axis = None;
                        }
                    });
                } else {
                    let mut confirming = ui
                        .ctx()
                        .data(|d| d.get_temp::<bool>(replace_confirm_id).unwrap_or(false));
                    ui.horizontal_wrapped(|ui| {
                        if !confirming {
                            if ui.small_button("Replace geometry…").clicked() {
                                confirming = true;
                            }
                        } else {
                            ui.label("Replace with:");
                            if ui.small_button("plate (2D)").clicked() {
                                g = plate(1.0, 0.5);
                                m.h = 0.05;
                                m.sweep = None;
                                m.sweep_axis = None;
                                confirming = false;
                            }
                            if ui.small_button("block (3D swept)").clicked() {
                                g = plate(1.0, 0.5);
                                m.h = 0.1;
                                m.sweep = Some(vec![SweepLayer {
                                    thickness: 1.0,
                                    n: 8,
                                    domain_offset: 0,
                                    fill: None,
                                    regions: None,
                                }]);
                                m.sweep_axis = None;
                                confirming = false;
                            }
                            if ui.small_button("Cancel").clicked() {
                                confirming = false;
                            }
                        }
                    });
                    ui.ctx()
                        .data_mut(|d| d.insert_temp(replace_confirm_id, confirming));
                }

                crate::geomui::show_with_ext(ui, &mut self.geom_ui, &mut g, Some(&mut geom_ext));
            },
        );
        if geom_ext.open_add_feature {
            self.open_picker(ui.ctx(), crate::picker::PickerKind::AddFeature);
        }
        if let Some(reg) = geom_ext.open_material_region.take() {
            let pid = active_phys.clone().or_else(|| {
                self.engine
                    .project()
                    .physics
                    .first()
                    .map(|p| p.physics.clone())
            });
            if let Some(physics_id) = pid {
                let key = resolve_material_key(&self.material_regions(), &reg);
                self.open_picker(
                    ui.ctx(),
                    crate::picker::PickerKind::Material {
                        target_region: Some(key),
                        physics_id,
                        allow_custom: true,
                    },
                );
            }
        }

        // ---- Mesh section
        ui.add_space(8.0);
        let mut build_clicked = false;
        let mesh_badge = if m.h > 0.0 && m.h.is_finite() {
            Some(fmt::length_with(m.h, units.length))
        } else {
            None
        };
        let dirty_preview = g != self.engine.project().geometry
            || m != self.engine.project().mesh
            || self.geometry_dirty;
        kit::shaded_section(
            ui,
            theme::SectionTone::Geometry,
            "Mesh & Discretization",
            mesh_badge.as_deref(),
            |ui| {
                ui.horizontal(|ui| {
                    ui.label("element size h (m)");
                    num_id(ui, "mesh_h", &mut m.h);
                    if m.h > 0.0 && m.h.is_finite() {
                        ui.weak(fmt::length_with(m.h, units.length));
                    }
                });
                let mesh_hint = if g.dim == 3 {
                    if m.sweep.as_ref().is_some_and(|s| !s.is_empty()) {
                        format!(
                            "3D swept model along {}; the size rules of the model refine it",
                            m.resolved_sweep_axis().name()
                        )
                    } else {
                        "3D model; the size rules of the model refine it".to_string()
                    }
                } else if m.sweep.as_ref().is_some_and(|s| !s.is_empty()) {
                    format!(
                    "3D swept model (cross-section along {}); the size rules of the model refine it",
                    m.resolved_sweep_axis().name()
                )
                } else {
                    "2D model, x-z cross-section; the size rules of the model refine it".to_string()
                };
                ui.add(egui::Label::new(RichText::new(mesh_hint).weak()).wrap());
                if is_dfs {
                    ui.weak("Diffusion physics has no wavelength — mesh sizing is geometry-based.");
                } else {
                    ui.checkbox(&mut m.physics_sizing, "size the mesh from the physics")
                    .on_hover_text("Elements are made fine enough for the wavelength of the study in each material (points per wavelength by element order). Applies to EM waves and solid-mechanics eigenfrequencies; the sizes of the model still apply.");
                    if m.physics_sizing {
                        let mut ppw = m.points_per_wavelength.unwrap_or(0.0);
                        ui.horizontal(|ui| {
                            ui.label("points per wavelength (0 = by element order)");
                            if num_id(ui, "ppw", &mut ppw).changed() {
                                m.points_per_wavelength = (ppw > 0.0).then_some(ppw);
                            }
                        });
                    }
                }
                let mut adaptive = m.adapt_scale.is_some();
                ui.horizontal(|ui| {
                if ui.checkbox(&mut adaptive, "adaptive mesh").on_hover_text("Metric adaptation towards the sizes of the model: the boundary and interface vertices lie on the exact curves. The factor scales every size (below one is finer).").changed() {
                    m.adapt_scale = adaptive.then_some(1.0);
                }
                if let Some(s) = &mut m.adapt_scale {
                    ui.label("size factor");
                    num_id(ui, "adapt_s", s);
                }
            });
                let cur_pml_mode = m.resolved_pml_mode();
                ui.horizontal(|ui| {
                ui.label("absorbing layers");
                for (val, label, tip) in [
                    (
                        nyx_engine::PmlModeRequest::Auto,
                        "Auto",
                        "Structured native Quad/Prism/Hex layers whenever the geometry has absorbing layers (default).",
                    ),
                    (
                        nyx_engine::PmlModeRequest::Structured,
                        "Structured",
                        "Always build structured Quad/Prism/Hex absorbing layers.",
                    ),
                    (
                        nyx_engine::PmlModeRequest::Inline,
                        "Inline",
                        "Legacy unstructured simplex triangulation inside inward CAD-sliced PML domains.",
                    ),
                ] {
                    if ui.selectable_label(cur_pml_mode == val, label).on_hover_text(tip).clicked() {
                        m.pml_mode = val;
                        m.structured_pml = None;
                    }
                }
            });
                if g.dim == 2 || g.dim == 3 {
                    sweep_editor(ui, &mut m.sweep, &mut m.sweep_axis, units);
                }
                ui.add_space(6.0);
                let changed =
                    g != self.geom_edit || m != self.mesh_edit || !geom_ext.renames.is_empty();
                self.geom_edit = g;
                self.mesh_edit = m;
                if changed {
                    self.geometry_dirty = true;
                    self.migrate_and_prune_materials(&geom_ext.renames);
                    let ctx = ui.ctx().clone();
                    self.edits_changed(&ctx);
                }
                let ctx = ui.ctx().clone();
                self.feedback_tick(&ctx);
                self.feedback_lines(ui);
                ui.add_space(4.0);
                let is_meshing = self.job_kind == Some(crate::app::JobKind::Mesh);
                self.vp.meshing_active = is_meshing;
                ui.horizontal(|ui| {
                    let b = ui
                        .add_enabled_ui(self.busy.is_none(), |ui| {
                            if dirty_preview {
                                kit::secondary_accent(ui, "Build mesh")
                            } else {
                                kit::ghost(ui, "Build mesh")
                            }
                        })
                        .inner;
                    if b.clicked() {
                        build_clicked = true;
                    }
                    if is_meshing {
                        ui.spinner();
                        ui.label(RichText::new("Meshing…").color(theme::activity_text(ui.ctx())));
                    } else if dirty_preview {
                        ui.weak("(geometry or mesh settings changed)");
                    }
                });
            },
        );
        if build_clicked {
            self.rebuild_mesh();
        }

        ui.add_space(8.0);
        if let Some(v) = self.doc.view.clone() {
            let diag_summary = format!("{} cells", v.n_cells);
            kit::shaded_section_collapsible(
                ui,
                "mesh_stats_card",
                theme::SectionTone::Neutral,
                "Mesh Diagnostics",
                &diag_summary,
                true,
                |ui| {
                    ui.label(format!(
                        "{}D · {} points · {} cells · {} boundary facets",
                        v.dim,
                        v.points.len(),
                        v.n_cells,
                        if v.dim == 2 {
                            v.segs.len()
                        } else {
                            v.tris.len()
                        }
                    ));
                    if let Some(model) = self.doc.model.clone() {
                        if let Some(r) = model.report() {
                            if !r.element_counts.is_empty() {
                                let breakdown: Vec<String> = r
                                    .element_counts
                                    .iter()
                                    .map(|(k, c)| format!("{k}: {c}"))
                                    .collect();
                                ui.weak(format!("elements: {}", breakdown.join(", ")));
                            }
                            if let Some(a) = &r.adaptation {
                                ui.weak(format!(
                                "adaptation: {} iterations, {} to {} cells, worst element quality {:.2}",
                                a.iterations, a.cells_start, a.cells_end, a.q_min
                            ));
                            }
                        }
                        let paint = self.region_paint(&v);
                        let canvas_mode =
                            theme::canvas_mode(ui.ctx(), self.shell.settings().canvas == "theme");
                        let native_counts = native_cells_by_domain(model.as_ref());
                        let all_regs = model.regions();
                        let mut pml_by_parent: BTreeMap<String, Vec<(i32, String, usize)>> =
                            BTreeMap::new();
                        let mut parents: Vec<(i32, String, usize)> = Vec::new();
                        let mut parent_names: BTreeSet<String> = BTreeSet::new();
                        for (id, name) in &all_regs {
                            if !name.contains('.') && !paint.pml.contains_key(id) {
                                parent_names.insert(name.clone());
                            }
                        }
                        for (id, name) in &all_regs {
                            let cells = native_counts.get(id).copied().unwrap_or(0);
                            if let Some((base, _)) = name.split_once('.') {
                                if parent_names.contains(base) || paint.pml.contains_key(id) {
                                    pml_by_parent.entry(base.to_string()).or_default().push((
                                        *id,
                                        name.clone(),
                                        cells,
                                    ));
                                    continue;
                                }
                            }
                            if paint.pml.contains_key(id) {
                                let base = name.split('.').next().unwrap_or(name).to_string();
                                pml_by_parent.entry(base).or_default().push((
                                    *id,
                                    name.clone(),
                                    cells,
                                ));
                            } else {
                                parents.push((*id, name.clone(), cells));
                            }
                        }
                        for (base, children) in &pml_by_parent {
                            if !parents.iter().any(|(_, n, _)| n == base) {
                                if let Some((first_id, _, _)) = children.first() {
                                    parents.push((*first_id, base.clone(), 0));
                                }
                            }
                        }
                        if !parents.is_empty() {
                            ui.add_space(4.0);
                            egui::Grid::new("mesh_stats_regions")
                                .num_columns(3)
                                .striped(true)
                                .spacing([10.0, 3.0])
                                .show(ui, |ui| {
                                    for (id, name, cells) in &parents {
                                        paint_region_swatch(ui, paint.style(*id), canvas_mode);
                                        let pmls = pml_by_parent.get(name);
                                        let n_pml = pmls.map_or(0, Vec::len);
                                        let name_lbl = if n_pml > 0 {
                                            format!(
                                                "{name} + {n_pml} PML region{}",
                                                if n_pml == 1 { "" } else { "s" }
                                            )
                                        } else {
                                            name.clone()
                                        };
                                        let lbl_resp = ui.label(&name_lbl);
                                        if let Some(sub) = pmls {
                                            let detail: Vec<String> = sub
                                                .iter()
                                                .map(|(_, sn, sc)| format!("{sn}: {sc} cells"))
                                                .collect();
                                            lbl_resp.on_hover_text(detail.join("\n"));
                                        }
                                        let pml_cells: usize =
                                            pmls.map_or(0, |v| v.iter().map(|(_, _, c)| *c).sum());
                                        let cell_text = if n_pml > 0 {
                                            format!("{cells} (+{pml_cells} PML)")
                                        } else {
                                            format!("{cells}")
                                        };
                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                ui.monospace(cell_text);
                                            },
                                        );
                                        ui.end_row();
                                    }
                                });
                        }
                    }
                    if v.boundary_labels.len() <= 16 {
                        let blist: Vec<String> =
                            v.boundary_labels.iter().map(i32::to_string).collect();
                        ui.weak(format!("boundaries: {}", blist.join(", ")));
                    } else {
                        ui.weak(format!("boundaries: {} labels", v.boundary_labels.len()));
                    }
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut self.show_edges, "edges");
                        ui.checkbox(&mut self.show_numbers, "boundary numbers");
                    });
                },
            );
        } else {
            ui.weak("no mesh yet");
        }
    }

    // ------------------------------------------------------------------ materials

    /// The regions of the model by base name (the absorbing pieces `name.pml_*` belong to `name`), with the key a material is stored under.
    pub(crate) fn material_regions(&self) -> Vec<(String, String)> {
        let cached = self.cached_geom_eval();
        if !cached.domains.is_empty() {
            return cached.regions;
        }
        let all = &self.domain_names;
        let mut seen: Vec<(String, String)> = vec![];
        for (_, n) in all {
            let base = n.split('.').next().unwrap_or(n).to_string();
            if !seen.iter().any(|(b, _)| *b == base) {
                let key = material_key(&base, all);
                seen.push((base, key));
            }
        }
        seen
    }

    /// Removes or migrates material assignments across all physics when regions rename or PML wildcard coverage changes.
    pub fn migrate_and_prune_materials(&mut self, renames: &[(String, String)]) {
        if self.geom_edit.features.is_empty() {
            let specs: Vec<(String, ProblemSpec)> = self
                .engine
                .project()
                .physics
                .iter()
                .filter(|s| !s.materials.is_empty())
                .map(|s| {
                    let mut sp = s.clone();
                    sp.materials.clear();
                    (sp.physics.clone(), sp)
                })
                .collect();
            for (phys, sp) in specs {
                self.set_problem(&phys, &sp);
            }
            return;
        }
        let eval_ok = self.cached_geom_eval().eval_ok;
        let regions = self.material_regions();
        let specs: Vec<(String, ProblemSpec)> = self
            .engine
            .project()
            .physics
            .iter()
            .filter_map(|s| {
                let mut sp = s.clone();
                let orig = sp.materials.clone();

                // 1. Atomic region renames: `old -> new` (preserving PML wildcard target if covered).
                for (old, new) in renames {
                    let old_star = format!("{old}*");
                    let target_key = if regions.is_empty() {
                        new.clone()
                    } else {
                        resolve_material_key(&regions, new)
                    };
                    if let Some(m) = sp
                        .materials
                        .remove(old)
                        .or_else(|| sp.materials.remove(&old_star))
                    {
                        sp.materials.insert(target_key, m);
                    }
                }

                // 2. Reconcile `base <-> base*` transitions when Op::Pml covers/uncovers a region, and prune deleted regions.
                if eval_ok && !regions.is_empty() {
                    let mut next = BTreeMap::new();
                    for (base, expected_key) in &regions {
                        let star = format!("{base}*");
                        if let Some(m) = sp
                            .materials
                            .get(expected_key)
                            .or_else(|| sp.materials.get(base))
                            .or_else(|| sp.materials.get(&star))
                        {
                            next.insert(expected_key.clone(), m.clone());
                        }
                    }
                    sp.materials = next;
                }

                (sp.materials != orig).then_some((sp.physics.clone(), sp))
            })
            .collect();
        for (phys, sp) in specs {
            self.set_problem(&phys, &sp);
        }
    }

    #[allow(dead_code)]
    pub fn prune_stale_materials(&mut self) {
        self.migrate_and_prune_materials(&[]);
    }

    fn material_library_bar(&mut self, ui: &mut Ui, project_errors: &[String]) {
        ui.horizontal_wrapped(|ui| {
            if let Some(dir) = nyx_engine::materials::user_materials_dir() {
                ui.label(kit::muted(ui, "Custom .toml folder:"));
                ui.label(kit::mono(dir.display().to_string()).small())
                    .on_hover_text("Put custom .toml material files here (or set NYX_MATERIALS); they overlay bundled materials without hiding them.");
            }
            if ui.small_button("Reload").on_hover_text("Re-read bundled, NYX_MATERIALS, and user material folders from disk").clicked() {
                self.engine.reload_library();
            }
        });
        let total_issues = self.engine.library_notes.len() + project_errors.len();
        if total_issues > 0 {
            let badge = format!("{total_issues}");
            kit::shaded_section(
                ui,
                theme::SectionTone::Warning,
                "Material Library Issues",
                Some(&badge),
                |ui| {
                    ui.label(kit::muted(ui, "Valid materials remain loaded."));
                    for msg in self
                        .engine
                        .library_notes
                        .iter()
                        .chain(project_errors.iter())
                        .take(6)
                    {
                        ui.small(msg);
                    }
                    if total_issues > 6 {
                        ui.weak(format!("…and {} more issue(s)", total_issues - 6));
                    }
                },
            );
            ui.add_space(6.0);
        }
    }

    fn tab_materials(&mut self, ui: &mut Ui) {
        let Some(active) = self.active() else {
            ui.heading("Materials");
            ui.weak("The project has no physics: add one in the Physics tab.");
            return;
        };
        let Some(physics) = self.engine.registry().get(&active) else {
            return;
        };
        let props = physics.properties();
        let pname = physics.name();
        let Some(spec0) = self.engine.project().spec(&active).cloned() else {
            return;
        };
        let mut spec = spec0.clone();
        self.tab_heading(ui, "Materials");
        ui.label(format!(
            "What each region of the model is made of, for {pname}."
        ));
        let _raw_val = self.engine.list_materials_resilient().0;
        let proj_mat_errs = self.engine.list_materials_resilient().1;
        self.material_library_bar(ui, &proj_mat_errs);
        let all_domains = self.all_domain_entries();
        let regions = self.material_regions();
        if regions.is_empty() {
            ui.weak("Build the mesh to list the regions.");
            ui.add_space(6.0);
            self.material_import_panel(ui);
            return;
        }

        // Build parent domain IDs and PML sub-regions grouped under parent base name
        let mut parent_id_of: BTreeMap<String, i32> = BTreeMap::new();
        let mut pml_children: BTreeMap<String, Vec<(i32, String)>> = BTreeMap::new();
        for (id, name) in &all_domains {
            if let Some((base, _)) = name.split_once('.') {
                pml_children
                    .entry(base.to_string())
                    .or_default()
                    .push((*id, name.clone()));
            } else {
                parent_id_of.entry(name.clone()).or_insert(*id);
            }
        }

        // Top warning banner when active physics has unassigned regions (B4) or parked regions
        let parked_regions = crate::calm::parked_region_names_app(self);
        let total = regions.len();
        let assigned = regions
            .iter()
            .filter(|(base, key)| {
                spec.materials.contains_key(key) || spec.materials.contains_key(base)
            })
            .count();
        let mut unpark_all_req = false;
        if assigned < total {
            let sub_lbl = fmt::physics_sub_label(&active, &spec.study.kind);
            let donor = self
                .engine
                .project()
                .physics
                .iter()
                .find(|s| s.physics != active && !s.materials.is_empty())
                .map(|s| {
                    (
                        fmt::physics_sub_label(&s.physics, &s.study.kind),
                        s.materials.clone(),
                    )
                });
            let warn_badge = format!("{assigned}/{total}");
            kit::shaded_section(
                ui,
                theme::SectionTone::Warning,
                "Material Assignment",
                Some(&warn_badge),
                |ui| {
                    ui.horizontal_wrapped(|ui| {
                    kit::glyph(ui, kit::State::Waiting);
                    ui.label(
                        RichText::new(format!(
                            "{sub_lbl} needs materials for {total} region(s) ({assigned} of {total} assigned)"
                        ))
                        .color(theme::activity_text(ui.ctx())),
                    );
                });
                    ui.horizontal_wrapped(|ui| {
                        if let Some((donor_lbl, donor_mats)) = donor {
                            if ui
                                .small_button(format!("Use the same as {donor_lbl}"))
                                .clicked()
                            {
                                for (base, key) in &regions {
                                    if let Some(m) =
                                        donor_mats.get(key).or_else(|| donor_mats.get(base))
                                    {
                                        spec.materials.insert(key.clone(), m.clone());
                                    }
                                }
                            }
                        }
                        if !parked_regions.is_empty()
                            && ui
                                .small_button(format!("Restore {} parked", parked_regions.len()))
                                .clicked()
                        {
                            unpark_all_req = true;
                        }
                    });
                },
            );
            ui.add_space(6.0);
        } else if !parked_regions.is_empty() {
            kit::shaded_section(
                ui,
                theme::SectionTone::Warning,
                "Parked Draft Regions",
                Some(&format!("{}", parked_regions.len())),
                |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.label(kit::muted(
                            ui,
                            format!(
                                "Excluded from active mesh/solve: {}",
                                parked_regions.join(", ")
                            ),
                        ));
                        if ui.small_button("Restore all").clicked() {
                            unpark_all_req = true;
                        }
                    });
                },
            );
            ui.add_space(6.0);
        }

        // Build searchable grouped catalog from engine.list_materials_resilient()
        let entries = build_material_catalog(&self.engine);
        if entries.is_empty() {
            ui.colored_label(
                theme::activity_text(ui.ctx()),
                "No valid material files were found (put .toml files in your custom materials folder above, set NYX_MATERIALS, or fix any issues listed above).",
            );
        }

        let recent_id = egui::Id::unique("recent_materials");
        let mut recent: Vec<String> = ui
            .ctx()
            .data(|d| d.get_temp::<Vec<String>>(recent_id).unwrap_or_default());
        let record_recent = |recent: &mut Vec<String>, name: &str| {
            recent.retain(|x| x != name);
            recent.insert(0, name.to_string());
            recent.truncate(5);
        };

        let mut open_picker_req: Option<crate::picker::PickerKind> = None;
        let open_picker_now = self.active_picker().open.clone();
        let mut park_req: Option<String> = None;
        let mut unpark_req: Option<String> = None;
        let mut clear_mat: Option<(String, String)> = None;
        let mut apply_assign_all: Option<MaterialAssign> = None;
        let mut make_custom: Option<String> = None;
        let assign_badge = format!("{assigned}/{total}");
        kit::shaded_section(
            ui,
            theme::SectionTone::Materials,
            "Region Assignments",
            Some(&assign_badge),
            |ui| {
                let apply_all_on = matches!(
                    open_picker_now,
                    Some(crate::picker::PickerKind::Material { target_region: None, ref physics_id, .. }) if physics_id == &active
                );
                ui.horizontal(|ui| {
                    ui.label("All regions:");
                    if ui
                        .selectable_label(apply_all_on, "apply material...")
                        .on_hover_text(
                            "Open third selection sidebar to assign a material to every region",
                        )
                        .clicked()
                    {
                        open_picker_req = Some(crate::picker::PickerKind::Material {
                            target_region: None,
                            physics_id: active.clone(),
                            allow_custom: false,
                        });
                    }
                });
                ui.add_space(4.0);

                // Compute paint & canvas mode so region swatches match the viewport
                let paint = self
                    .doc
                    .view
                    .as_ref()
                    .map(|v| self.region_paint(v))
                    .unwrap_or_else(|| {
                        let labels: Vec<i32> = all_domains.iter().map(|(id, _)| *id).collect();
                        let mut pml = BTreeMap::new();
                        for (id, name) in &all_domains {
                            if name.contains('.') {
                                pml.insert(*id, 3.0);
                            }
                        }
                        regions::assign_with_pml(
                            &labels,
                            |l| {
                                all_domains
                                    .iter()
                                    .find(|(id, _)| *id == l)
                                    .map_or_else(|| l.to_string(), |(_, n)| n.clone())
                            },
                            true,
                            &pml,
                        )
                    });
                let canvas_mode =
                    theme::canvas_mode(ui.ctx(), self.shell.settings().canvas == "theme");
                let mut hovered_domains: Vec<i32> = Vec::new();
                let units = self.display_units();

                for (base, key) in &regions {
                    let dom_id = parent_id_of
                        .get(base)
                        .copied()
                        .or_else(|| {
                            all_domains
                                .iter()
                                .find(|(_, n)| n == base)
                                .map(|(id, _)| *id)
                        })
                        .unwrap_or(1);
                    let cur = spec
                        .materials
                        .get(key)
                        .or_else(|| spec.materials.get(base))
                        .cloned();
                    let is_parked = parked_regions.iter().any(|p| p == base);
                    let expand_id = ui.make_persistent_id(("mat_expand", &active, key));
                    let mut expanded = ui
                        .ctx()
                        .data(|d| d.get_temp::<bool>(expand_id).unwrap_or(false));
                    let is_props = matches!(
                        cur,
                        Some(MaterialAssign::Props(_)) | Some(MaterialAssign::PropsTensor(_))
                    );

                    let cur_for_menu = cur.clone();
                    let key_clone = key.clone();
                    let base_clone = base.clone();
                    let can_park = regions.len().saturating_sub(parked_regions.len()) >= 2;
                    let card_resp = kit::plain_card_r(ui, |ui| {
                        // Compact 1-row header
                        let row = ui.horizontal_wrapped(|ui| {
                        paint_region_swatch(ui, paint.style(dom_id), canvas_mode);
                        kit::readonly_chip(ui, &format!("#{dom_id}"));
                        ui.label(RichText::new(base).strong());
                        let shown = match &cur {
                            Some(MaterialAssign::Named(n)) => n.clone(),
                            Some(MaterialAssign::Oriented { material, .. }) => format!("{material} (rotated)"),
                            Some(MaterialAssign::Override { material, .. }) => format!("{material} (modified)"),
                            Some(MaterialAssign::Props(_)) | Some(MaterialAssign::PropsTensor(_)) => "Custom values".into(),
                            None => "none".into(),
                        };
                        let picking_this = matches!(
                            &open_picker_now,
                            Some(crate::picker::PickerKind::Material { target_region: Some(tr), physics_id, .. })
                                if tr == key && physics_id == &active
                        );
                        if ui
                            .selectable_label(picking_this, &shown)
                            .on_hover_text("Open searchable material picker in the third sidebar")
                            .clicked()
                        {
                            open_picker_req = Some(crate::picker::PickerKind::Material {
                                target_region: Some(key.clone()),
                                physics_id: active.clone(),
                                allow_custom: true,
                            });
                        }
                        if is_parked {
                            kit::badge(ui, theme::warm(ui.ctx()), theme::activity_text(ui.ctx()), "Parked");
                            if ui.small_button("Restore").on_hover_text("Include this region back in mesh & solve").clicked() {
                                unpark_req = Some(base.clone());
                            }
                        } else if cur.is_none()
                            && can_park
                            && ui.small_button("Park region").on_hover_text("Exclude unassigned draft region via active_domains so other regions can solve cleanly").clicked()
                        {
                            park_req = Some(base.clone());
                        }
                        if let Some(n) = cur.as_ref().and_then(|m| m.library_name()) {
                            if let Some(ent) = entries.iter().find(|e| e.name == n) {
                                if !ent.preview.is_empty() {
                                    ui.weak(&ent.preview);
                                }
                            }
                        }
                        if !is_props
                            && cur.is_some()
                            && kit::icon_button(
                                ui,
                                ("mat_exp_btn", &active, key),
                                if expanded {
                                    crate::icons::Icon::ChevronDown
                                } else {
                                    crate::icons::Icon::ChevronRight
                                },
                                "Details, orientation & evaluator",
                                true,
                                false,
                            )
                            .activated
                        {
                            expanded = !expanded;
                        }
                        let mat_tray_key = format!("mat_{active}_{key}");
                        kit::row_overflow_button(ui, &mat_tray_key, "Region actions");
                    });
                        if row.response.hovered() {
                            hovered_domains.push(dom_id);
                        }
                        if kit::is_row_tray_open(ui.ctx(), &format!("mat_{active}_{key}")) {
                            kit::show_row_tray(ui, ("mat_tray", &active, key), |ui| {
                                if kit::tray_button(
                                    ui,
                                    "Apply to all regions",
                                    cur_for_menu.is_some(),
                                    false,
                                )
                                .activated
                                {
                                    apply_assign_all = cur_for_menu.clone();
                                }
                                if kit::tray_button(ui, "Switch to Custom values", !is_props, false)
                                    .activated
                                {
                                    make_custom = Some(key_clone.clone());
                                    expanded = true;
                                }
                                if is_parked {
                                    if kit::tray_button(ui, "Restore region", true, false).activated
                                    {
                                        unpark_req = Some(base_clone.clone());
                                    }
                                } else if can_park
                                    && kit::tray_button(ui, "Park region", true, false).activated
                                {
                                    park_req = Some(base_clone.clone());
                                }
                                if kit::tray_button(
                                    ui,
                                    "Clear material",
                                    cur_for_menu.is_some(),
                                    true,
                                )
                                .activated
                                {
                                    clear_mat = Some((key_clone.clone(), base_clone.clone()));
                                }
                                if kit::tray_button(ui, "Copy region name", true, false).activated {
                                    ui.ctx().copy_text(base_clone.clone());
                                }
                            });
                        }

                        // Expanded details or custom properties editor
                        match spec
                            .materials
                            .get(key)
                            .cloned()
                            .or_else(|| spec.materials.get(base).cloned())
                        {
                            Some(MaterialAssign::Named(n)) if expanded => {
                                self.material_summary(ui, &n, &mut spec, key, None);
                            }
                            Some(MaterialAssign::Oriented {
                                material,
                                euler_deg,
                            }) => {
                                if expanded {
                                    self.material_summary(
                                        ui,
                                        &material,
                                        &mut spec,
                                        key,
                                        Some(euler_deg),
                                    );
                                } else {
                                    ui.weak(format!(
                                        "Bunge angles: [{:.1}°, {:.1}°, {:.1}°]",
                                        euler_deg[0], euler_deg[1], euler_deg[2]
                                    ));
                                }
                            }
                            Some(MaterialAssign::Override {
                                material,
                                euler_deg,
                                overrides,
                            }) => {
                                if expanded {
                                    self.material_summary(ui, &material, &mut spec, key, euler_deg);
                                    for (ov_name, ov_val) in &overrides {
                                        ui.horizontal(|ui| {
                                            ui.label(ov_name);
                                            ui.monospace(format!("{ov_val:?}"));
                                        });
                                    }
                                } else if let Some(ed) = euler_deg {
                                    ui.weak(format!(
                                        "Bunge angles: [{:.1}°, {:.1}°, {:.1}°]",
                                        ed[0], ed[1], ed[2]
                                    ));
                                }
                            }
                            Some(MaterialAssign::Props(mut map)) => {
                                let mut edited = false;
                                let needed: Vec<&PropDesc> = props
                                    .iter()
                                    .filter(|p| {
                                        p.kind != PropKind::Matrix3x6
                                            && is_prop_needed_for_study(
                                                &active,
                                                &spec.study.kind,
                                                p,
                                            )
                                    })
                                    .collect();
                                let other: Vec<&PropDesc> = props
                                    .iter()
                                    .filter(|p| {
                                        p.kind != PropKind::Matrix3x6
                                            && !is_prop_needed_for_study(
                                                &active,
                                                &spec.study.kind,
                                                p,
                                            )
                                    })
                                    .collect();
                                egui::Grid::new(format!("props_{key}")).num_columns(3).show(
                                    ui,
                                    |ui| {
                                        for p in needed {
                                            let mut v =
                                                map.get(&p.name).copied().unwrap_or_else(|| {
                                                    p.default.unwrap_or_else(|| {
                                                        crate::examples::typical(&p.name)
                                                    })
                                                });
                                            ui.label(&p.label);
                                            if num_id(ui, ("mat_prop", key, &p.name), &mut v)
                                                .changed()
                                            {
                                                map.insert(p.name.clone(), v);
                                                edited = true;
                                            }
                                            let unit_txt = if p.unit == "m" && v != 0.0 {
                                                fmt::length_with(v, units.length)
                                            } else if p.unit == "Hz" && v > 0.0 {
                                                fmt::freq_with(v, units.frequency)
                                            } else {
                                                p.unit.clone()
                                            };
                                            ui.weak(unit_txt);
                                            ui.end_row();
                                        }
                                    },
                                );
                                if !other.is_empty() {
                                    egui::CollapsingHeader::new(
                                        "Other properties (not used by this study)",
                                    )
                                    .id_salt(("props_other", key))
                                    .default_open(false)
                                    .show(ui, |ui| {
                                        egui::Grid::new(format!("props_other_{key}"))
                                            .num_columns(3)
                                            .show(ui, |ui| {
                                                for p in other {
                                                    let mut v = map
                                                        .get(&p.name)
                                                        .copied()
                                                        .unwrap_or_else(|| {
                                                            p.default.unwrap_or_else(|| {
                                                                crate::examples::typical(&p.name)
                                                            })
                                                        });
                                                    ui.label(&p.label);
                                                    if num_id(
                                                        ui,
                                                        ("mat_prop_other", key, &p.name),
                                                        &mut v,
                                                    )
                                                    .changed()
                                                    {
                                                        map.insert(p.name.clone(), v);
                                                        edited = true;
                                                    }
                                                    ui.weak(&p.unit);
                                                    ui.end_row();
                                                }
                                            });
                                    });
                                }
                                if edited {
                                    spec.materials
                                        .insert(key.clone(), MaterialAssign::Props(map));
                                }
                            }
                            Some(MaterialAssign::PropsTensor(map)) => {
                                for p in &props {
                                    if let Some(v) = map.get(&p.name) {
                                        ui.horizontal(|ui| {
                                            ui.label(&p.label);
                                            ui.monospace(format!("{v:?}"));
                                            ui.weak(&p.unit);
                                        });
                                    }
                                }
                            }
                            None => {
                                ui.weak("No material assigned.");
                            }
                            _ => {}
                        }

                        // Indented PML child rows under their parent (C3)
                        if let Some(pmls) = pml_children.get(base) {
                            for (pml_id, pml_name) in pmls {
                                let child_r = ui.horizontal(|ui| {
                                    ui.add_space(16.0);
                                    paint_region_swatch(ui, paint.style(*pml_id), canvas_mode);
                                    kit::readonly_chip(ui, &format!("#{pml_id}"));
                                    ui.label(pml_name);
                                    ui.weak("same as parent");
                                });
                                if child_r.response.hovered() {
                                    hovered_domains.push(*pml_id);
                                }
                            }
                        }
                    });
                    card_resp.container_context_menu(|ui| {
                        if ui
                            .add_enabled(
                                cur_for_menu.is_some(),
                                egui::Button::new("Apply to all regions"),
                            )
                            .clicked()
                        {
                            apply_assign_all = cur_for_menu.clone();
                            ui.close();
                        }
                        if ui
                            .add_enabled(!is_props, egui::Button::new("Switch to Custom values"))
                            .clicked()
                        {
                            make_custom = Some(key_clone.clone());
                            expanded = true;
                            ui.close();
                        }
                        if is_parked {
                            if ui.button("Restore region").clicked() {
                                unpark_req = Some(base_clone.clone());
                                ui.close();
                            }
                        } else if can_park && ui.button("Park region").clicked() {
                            park_req = Some(base_clone.clone());
                            ui.close();
                        }
                        if ui
                            .add_enabled(
                                cur_for_menu.is_some(),
                                egui::Button::new("Clear material"),
                            )
                            .clicked()
                        {
                            clear_mat = Some((key_clone.clone(), base_clone.clone()));
                            ui.close();
                        }
                        if ui.button("Copy region name").clicked() {
                            ui.ctx().copy_text(base_clone.clone());
                            ui.close();
                        }
                    });
                    if card_resp.hovered() && !hovered_domains.contains(&dom_id) {
                        hovered_domains.push(dom_id);
                    }
                    ui.ctx().data_mut(|d| d.insert_temp(expand_id, expanded));
                }

                if let Some(ma) = apply_assign_all {
                    if let Some(n) = ma.library_name() {
                        record_recent(&mut recent, n);
                    }
                    for (_, k) in &regions {
                        spec.materials.insert(k.clone(), ma.clone());
                    }
                }
                if let Some(k) = make_custom {
                    let map: BTreeMap<String, f64> = props
                        .iter()
                        .filter(|p| p.kind != PropKind::Matrix3x6)
                        .map(|p| {
                            (
                                p.name.clone(),
                                p.default
                                    .unwrap_or_else(|| crate::examples::typical(&p.name)),
                            )
                        })
                        .collect();
                    spec.materials.insert(k, MaterialAssign::Props(map));
                }
                if let Some((k, b)) = clear_mat {
                    spec.materials.remove(&k);
                    spec.materials.remove(&b);
                }

                ui.ctx().data_mut(|d| d.insert_temp(recent_id, recent));
                self.vp.ext_highlight_domains = hovered_domains;
            },
        );

        if spec != spec0 {
            self.set_problem(&active, &spec);
        }
        if let Some(pk) = open_picker_req {
            self.open_picker(ui.ctx(), pk);
        }
        if unpark_all_req {
            self.mesh_edit.active_domains = None;
            let _ = self.cmd("set_mesh", json!({ "active_domains": Value::Null }));
            self.forget_validated();
        } else if let Some(reg) = park_req {
            crate::calm::park_region_app(self, &reg);
        } else if let Some(reg) = unpark_req {
            crate::calm::unpark_region_app(self, &reg);
        }
        ui.add_space(6.0);
        ui.weak("Library values are typical room-temperature numbers with their sources written in the files; check them for your application.");
        ui.add_space(6.0);
        self.material_import_panel(ui);
    }

    /// Expanded details for a library material: full description, crystal orientation (when anisotropic),
    /// live (T, f, d) evaluation, and source TOML file.
    fn material_summary(
        &mut self,
        ui: &mut Ui,
        name: &str,
        spec: &mut ProblemSpec,
        key: &str,
        oriented: Option<[f64; 3]>,
    ) {
        match self.engine.describe_material(name) {
            Ok(d) => {
                if let Some(desc) = d["description"].as_str().filter(|s| !s.is_empty()) {
                    ui.weak(desc);
                }
                let mut parts: Vec<String> = vec![];
                if let Some(k) = d["kind"].as_str() {
                    parts.push(k.to_string());
                }
                if let Some(pg) = d["point_group"].as_str() {
                    parts.push(format!("pg: {pg}"));
                }
                if let Some(c) = d["elastic"]["class"].as_str() {
                    parts.push(format!("elastic: {c}"));
                }
                if d["optical"] == true {
                    parts.push("optical".into());
                }
                if d["thermal"] == true {
                    parts.push("thermal".into());
                }
                if d["dielectric"] == true {
                    parts.push("dielectric".into());
                } else if d["electrical"] == true {
                    parts.push("electrical".into());
                }
                if d["superconducting"] == true {
                    parts.push("superconducting (BCS)".into());
                }
                if d["piezoelectric"] == true {
                    parts.push("piezoelectric".into());
                }
                if d["photoelastic"] == true {
                    parts.push("photoelastic".into());
                }
                if d["electro_optic"] == true {
                    parts.push("electro-optic".into());
                }
                if d["viscoelastic"] == true {
                    parts.push("viscoelastic".into());
                }
                if d["interfaces"] == true {
                    parts.push("TLS interfaces".into());
                }
                if !parts.is_empty() {
                    ui.weak(parts.join("  ·  "));
                }

                // Show crystal axes rotation control only when material is anisotropic (or already rotated)
                let is_aniso = d["point_group"]
                    .as_str()
                    .is_some_and(|pg| pg != "isotropic")
                    || d["elastic"]["class"]
                        .as_str()
                        .is_some_and(|c| c != "isotropic");
                if is_aniso || oriented.is_some() {
                    match oriented {
                        None => {
                            let mut rotated = false;
                            if ui
                                .checkbox(&mut rotated, "crystal axes rotated in the wafer")
                                .changed()
                                && rotated
                            {
                                spec.materials.insert(
                                    key.to_string(),
                                    MaterialAssign::Oriented {
                                        material: name.to_string(),
                                        euler_deg: [0.0; 3],
                                    },
                                );
                            }
                        }
                        Some(mut euler_deg) => {
                            let mut keep = true;
                            ui.checkbox(&mut keep, "crystal axes rotated in the wafer");
                            let mut edited = false;
                            ui.horizontal(|ui| {
                                ui.label("Bunge angles (degrees)");
                                for (i, a) in euler_deg.iter_mut().enumerate() {
                                    edited |= num_id(ui, ("bunge_angle", key, i), a).changed();
                                }
                            });
                            if !keep {
                                spec.materials.insert(
                                    key.to_string(),
                                    MaterialAssign::Named(name.to_string()),
                                );
                            } else if edited {
                                spec.materials.insert(
                                    key.to_string(),
                                    MaterialAssign::Oriented {
                                        material: name.to_string(),
                                        euler_deg,
                                    },
                                );
                            }
                        }
                    }
                }

                egui::CollapsingHeader::new("Live (T, f, d) evaluator")
                    .id_salt(format!("eval_{key}_{name}"))
                    .default_open(false)
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.label("T (K):");
                            num_id(ui, ("eval_t", key), &mut self.mat_fetch.eval_temp_k);
                            ui.label("f (GHz):");
                            num_id(ui, ("eval_f", key), &mut self.mat_fetch.eval_freq_ghz);
                            if d["superconducting"] == true {
                                ui.label("d (nm):");
                                num_id(ui, ("eval_d", key), &mut self.mat_fetch.eval_thickness_nm);
                            }
                        });
                        let t_k = self.mat_fetch.eval_temp_k.max(0.001);
                        let f_hz = self.mat_fetch.eval_freq_ghz.max(1e-6) * 1.0e9;
                        let d_m = self.mat_fetch.eval_thickness_nm.max(0.1) * 1.0e-9;
                        if let Ok(ev) = self.engine.evaluate_material(name, Some(t_k), Some(f_hz), None, None, Some(d_m), None, None) {
                            if let Some(th) = ev.get("thermal") {
                                if let Some(cp) = th["specific_heat_j_kgk"].as_f64() {
                                    ui.weak(format!("Cp({t_k:.2} K) = {cp:.4e} J/(kg*K)"));
                                }
                            }
                            if let Some(dl) = ev.get("dielectric") {
                                let exx = dl["eps_re"][0][0].as_f64().unwrap_or(1.0);
                                let ezz = dl["eps_re"][2][2].as_f64().unwrap_or(exx);
                                let td = dl["tan_delta_xx"].as_f64().unwrap_or(0.0);
                                ui.weak(format!("eps_r = ({exx:.3}, {ezz:.3}), tan delta = {td:.3e}"));
                            }
                            if let Some(sc) = ev.get("superconducting") {
                                let rs = sc["r_s_ohm_sq"].as_f64().unwrap_or(0.0);
                                let lk = sc["l_k_sq_h_sq"].as_f64().unwrap_or(0.0) * 1.0e12;
                                let gap = sc["delta_t_mev"].as_f64().unwrap_or(0.0);
                                ui.weak(format!("BCS: R_s = {rs:.3e} Ohm/sq, L_k = {lk:.3} pH/sq, Delta(T) = {gap:.3} meV"));
                            }
                        }
                    });
                if let Some(t) = d["toml"].as_str() {
                    egui::CollapsingHeader::new("material file")
                        .id_salt(format!("toml_{key}_{name}"))
                        .default_open(false)
                        .show(ui, |ui| {
                            ui.add(
                                egui::TextEdit::multiline(&mut t.to_string().as_str())
                                    .font(egui::TextStyle::Monospace)
                                    .desired_width(f32::INFINITY),
                            );
                        });
                }
            }
            Err(e) => {
                ui.colored_label(theme::danger(ui.ctx()), e.to_string());
            }
        }
    }

    /// Polls any background material download/search channel without spinning UI repaints.
    pub(crate) fn poll_material_fetch(&mut self) {
        use crate::state::MaterialBgMsg;
        let Some(rx) = &self.mat_fetch.pending else {
            return;
        };
        if let Ok(msg) = rx.try_recv() {
            self.mat_fetch.pending = None;
            self.mat_fetch.busy_label = None;
            match msg {
                MaterialBgMsg::Fetched { result } => match result {
                    Ok((nm, toml_text, save_dir)) => {
                        match self.engine.add_material(&nm, &toml_text) {
                            Ok(_) => {
                                let mut note = format!("Added '{nm}' to project.");
                                let mut is_err = false;
                                if let Some(dir) = save_dir {
                                    match self.engine.save_material_toml(&nm, &toml_text, &dir) {
                                        Ok(path) => {
                                            note = format!(
                                                "Added '{nm}' to project and saved {}.",
                                                path.display()
                                            )
                                        }
                                        Err(e) => {
                                            note = format!("Added '{nm}' to project, but saving to {} failed: {e}", dir.display());
                                            is_err = true;
                                        }
                                    }
                                }
                                self.mat_fetch.is_error = is_err;
                                self.mat_fetch.message = Some(note);
                            }
                            Err(e) => {
                                self.mat_fetch.is_error = true;
                                self.mat_fetch.message = Some(e.to_string());
                            }
                        }
                    }
                    Err(e) => {
                        self.mat_fetch.is_error = true;
                        self.mat_fetch.message = Some(e);
                    }
                },
                MaterialBgMsg::Searched { result } => match result {
                    Ok(v) => {
                        let mut rows = v["catalog_matches"].as_array().cloned().unwrap_or_default();
                        if let Some(live) = v["live_matches"].as_array() {
                            rows.extend(live.iter().cloned());
                        }
                        self.mat_fetch.is_error = false;
                        self.mat_fetch.message =
                            Some(format!("Found {} matching record(s).", rows.len()));
                        self.mat_fetch.search_results = rows;
                    }
                    Err(e) => {
                        self.mat_fetch.is_error = true;
                        self.mat_fetch.message = Some(e);
                    }
                },
            }
        }
    }

    /// Collapsed panel to download curated presets, search open databases asynchronously, or convert pasted database payloads (`refractiveindex.info`, `AFLOW`, `Materials Project`, `NumBAT`).
    fn material_import_panel(&mut self, ui: &mut Ui) {
        use crate::state::MaterialBgMsg;
        self.poll_material_fetch();
        let is_busy = self.mat_fetch.pending.is_some();
        let catalog = nyx_engine::material_fetch::remote_catalog();
        let formats = ["rii", "aflow", "mp", "numbat", "toml"];
        let opt_trim = |s: &str| {
            let t = s.trim();
            (!t.is_empty()).then(|| t.to_string())
        };
        egui::CollapsingHeader::new("Download or import material").id_salt("mat_import_panel").default_open(false).show(ui, |ui| {
            ui.weak("Fetch additional entries from open databases on demand (HTTPS, non-blocking background fetch) or paste an offline JSON/YAML/JSONC record.");
            if let Some(busy) = &self.mat_fetch.busy_label {
                ui.weak(format!("Working in background: {busy}..."));
            }
            if !catalog.is_empty() {
                if self.mat_fetch.preset >= catalog.len() {
                    self.mat_fetch.preset = 0;
                }
                let sel = &catalog[self.mat_fetch.preset];
                ui.horizontal(|ui| {
                    ui.label("Preset:");
                    egui::ComboBox::from_id_salt("mat_fetch_preset").selected_text(format!("[{}] {}", sel.domain, sel.id)).show_ui(ui, |ui| {
                        for (idx, entry) in catalog.iter().enumerate() {
                            if ui.selectable_label(self.mat_fetch.preset == idx, format!("[{}] {} ({})", entry.domain, entry.id, entry.format)).clicked() {
                                self.mat_fetch.preset = idx;
                                self.mat_fetch.source = entry.id.to_string();
                                self.mat_fetch.target.clear();
                                self.mat_fetch.name = entry.id.to_string();
                                self.mat_fetch.extends = entry.extends.unwrap_or("").to_string();
                                self.mat_fetch.description = entry.summary.to_string();
                            }
                        }
                    });
                    if ui.add_enabled(!is_busy, egui::Button::new("Download preset")).clicked() {
                        let preset = catalog[self.mat_fetch.preset].clone();
                        let name_ov = opt_trim(&self.mat_fetch.name).unwrap_or_else(|| preset.id.to_string());
                        let ext_ov = opt_trim(&self.mat_fetch.extends).or_else(|| preset.extends.map(str::to_string));
                        let desc_ov = opt_trim(&self.mat_fetch.description).or_else(|| Some(preset.summary.to_string()));
                        let save_dir = self.mat_fetch.save_to_library.then(nyx_engine::material_fetch::default_materials_folder).flatten();
                        let api_key = opt_trim(&self.mat_fetch.mp_api_key);
                        let (tx, rx) = std::sync::mpsc::channel();
                        self.mat_fetch.pending = Some(rx);
                        self.mat_fetch.busy_label = Some(format!("downloading {}", preset.id));
                        let ctx = ui.ctx().clone();
                        std::thread::spawn(move || {
                            let res = (|| -> Result<(String, String, Option<std::path::PathBuf>), String> {
                                let url = nyx_engine::material_fetch::resolve_remote_url(preset.format, preset.target).map_err(|e| e.to_string())?;
                                let raw = nyx_engine::material_fetch::fetch_url_text_with_api_key(&url, api_key.as_deref()).map_err(|e| e.to_string())?;
                                let toml = nyx_engine::material_fetch::convert_to_toml(preset.format, &raw, &name_ov, desc_ov.as_deref(), ext_ov.as_deref(), Some(&url)).map_err(|e| e.to_string())?;
                                Ok((name_ov, toml, save_dir))
                            })();
                            let _ = tx.send(MaterialBgMsg::Fetched { result: res });
                            ctx.request_repaint();
                        });
                    }
                });
                ui.weak(sel.summary);
            }

            ui.add_space(4.0);
            ui.horizontal(|ui| {
                ui.label("Search catalog:");
                ui.add(egui::TextEdit::singleline(&mut self.mat_fetch.search_query).hint_text("keyword or formula (e.g. Si, AlN, NbN)").desired_width(150.0));
                ui.checkbox(&mut self.mat_fetch.live_search, "live AFLOW/MP");
                if ui.add_enabled(!is_busy, egui::Button::new("Search")).clicked() {
                    let q = self.mat_fetch.search_query.trim().to_string();
                    let live = self.mat_fetch.live_search;
                    let key = opt_trim(&self.mat_fetch.mp_api_key);
                    let (tx, rx) = std::sync::mpsc::channel();
                    self.mat_fetch.pending = Some(rx);
                    self.mat_fetch.busy_label = Some(format!("searching '{q}'"));
                    let ctx = ui.ctx().clone();
                    std::thread::spawn(move || {
                        let eng = nyx_engine::Engine::new();
                        let res = eng.search_remote_materials(&q, None, None, live, key.as_deref()).map_err(|e| e.to_string());
                        let _ = tx.send(MaterialBgMsg::Searched { result: res });
                        ctx.request_repaint();
                    });
                }
            });
            for row in self.mat_fetch.search_results.iter().take(6) {
                let id = row["id"].as_str().unwrap_or("");
                let fmt = row["format"].as_str().unwrap_or("");
                let tgt = row["target"].as_str().unwrap_or("");
                let sum = row["summary"].as_str().unwrap_or("");
                ui.horizontal(|ui| {
                    if ui.small_button("Use").clicked() {
                        self.mat_fetch.source = fmt.to_string();
                        self.mat_fetch.target = tgt.to_string();
                        self.mat_fetch.name = id.to_string();
                        self.mat_fetch.description = sum.to_string();
                    }
                    ui.weak(format!("[{fmt}] {id}: {sum}"));
                });
            }

            ui.add_space(4.0);
            egui::Grid::new("mat_fetch_fields").num_columns(2).show(ui, |ui| {
                ui.label("Source / format:");
                ui.add(egui::TextEdit::singleline(&mut self.mat_fetch.source).hint_text("preset id, rii, aflow, mp, or numbat").desired_width(220.0));
                ui.end_row();
                ui.label("Entry / query:");
                ui.add(egui::TextEdit::singleline(&mut self.mat_fetch.target).hint_text("e.g. main/Si/nk/Green-2008 or mp-149").desired_width(220.0));
                ui.end_row();
                ui.label("Material name:");
                ui.add(egui::TextEdit::singleline(&mut self.mat_fetch.name).hint_text("optional slug").desired_width(220.0));
                ui.end_row();
                ui.label("Extends:");
                ui.add(egui::TextEdit::singleline(&mut self.mat_fetch.extends).hint_text("optional base material (e.g. silicon)").desired_width(220.0));
                ui.end_row();
                ui.label("Description:");
                ui.add(egui::TextEdit::singleline(&mut self.mat_fetch.description).hint_text("optional one-line comparison").desired_width(220.0));
                ui.end_row();
                ui.label("MP API key:");
                ui.add(egui::TextEdit::singleline(&mut self.mat_fetch.mp_api_key).password(true).hint_text("optional Materials Project key (stdin curl)").desired_width(220.0));
                ui.end_row();
            });
            ui.horizontal(|ui| {
                let save_hint = nyx_engine::material_fetch::default_materials_folder()
                    .map(|p| format!("Saves <name>.toml into {}", p.display()))
                    .unwrap_or_else(|| "No writable materials/ folder found".into());
                ui.checkbox(&mut self.mat_fetch.save_to_library, "save to materials/ folder").on_hover_text(save_hint);
                if ui.add_enabled(!is_busy, egui::Button::new("Download custom")).clicked() {
                    let src = self.mat_fetch.source.trim().to_string();
                    let tgt = opt_trim(&self.mat_fetch.target);
                    let nm = opt_trim(&self.mat_fetch.name);
                    let ext = opt_trim(&self.mat_fetch.extends);
                    let desc = opt_trim(&self.mat_fetch.description);
                    let key = opt_trim(&self.mat_fetch.mp_api_key);
                    let save_dir = self.mat_fetch.save_to_library.then(nyx_engine::material_fetch::default_materials_folder).flatten();
                    let (tx, rx) = std::sync::mpsc::channel();
                    self.mat_fetch.pending = Some(rx);
                    self.mat_fetch.busy_label = Some(format!("downloading {src}"));
                    let ctx = ui.ctx().clone();
                    std::thread::spawn(move || {
                        let mut eng = nyx_engine::Engine::new();
                        let res = eng
                            .fetch_material_with_key(&src, tgt.as_deref(), nm.as_deref(), desc.as_deref(), ext.as_deref(), false, None, key.as_deref())
                            .map(|v| {
                                let final_nm = v["name"].as_str().unwrap_or("imported").to_string();
                                let toml = v["imported_toml"].as_str().or_else(|| v["toml"].as_str()).unwrap_or("").to_string();
                                (final_nm, toml, save_dir)
                            })
                            .map_err(|e| e.to_string());
                        let _ = tx.send(MaterialBgMsg::Fetched { result: res });
                        ctx.request_repaint();
                    });
                }
            });

            ui.add_space(4.0);
            if self.mat_fetch.format >= formats.len() {
                self.mat_fetch.format = 0;
            }
            ui.horizontal(|ui| {
                ui.label("Offline import:");
                egui::ComboBox::from_id_salt("mat_import_fmt").selected_text(formats[self.mat_fetch.format]).show_ui(ui, |ui| {
                    for (idx, f) in formats.iter().enumerate() {
                        ui.selectable_value(&mut self.mat_fetch.format, idx, *f);
                    }
                });
                if ui.button("Import text").clicked() {
                    let nm = opt_trim(&self.mat_fetch.name).unwrap_or_else(|| "imported_material".into());
                    let ext = opt_trim(&self.mat_fetch.extends);
                    let desc = opt_trim(&self.mat_fetch.description);
                    let raw = self.mat_fetch.raw.clone();
                    let save_dir = self.mat_fetch.save_to_library.then(nyx_engine::material_fetch::default_materials_folder).flatten();
                    if formats[self.mat_fetch.format] == "toml" {
                        match self.engine.add_material(&nm, &raw) {
                            Ok(_) => {
                                let mut note = format!("Imported '{nm}' into project.");
                                let mut is_err = false;
                                if let Some(dir) = save_dir.as_deref() {
                                    match self.engine.save_material_toml(&nm, &raw, dir) {
                                        Ok(path) => note = format!("Imported '{nm}' into project and saved {}.", path.display()),
                                        Err(e) => {
                                            note = format!("Imported '{nm}' into project, but saving to {} failed: {e}", dir.display());
                                            is_err = true;
                                        }
                                    }
                                }
                                self.mat_fetch.is_error = is_err;
                                self.mat_fetch.message = Some(note);
                            }
                            Err(e) => {
                                self.mat_fetch.is_error = true;
                                self.mat_fetch.message = Some(e.to_string());
                            }
                        }
                    } else {
                        match self.engine.import_material(&nm, formats[self.mat_fetch.format], &raw, desc.as_deref(), ext.as_deref(), true, save_dir.as_deref()) {
                            Ok(v) => {
                                let added = v["name"].as_str().unwrap_or(&nm);
                                let mut note = format!("Imported '{added}' into project.");
                                if let Some(saved) = v["saved_path"].as_str() {
                                    note = format!("Imported '{added}' into project and saved {saved}.");
                                }
                                self.mat_fetch.is_error = false;
                                self.mat_fetch.message = Some(note);
                            }
                            Err(e) => {
                                self.mat_fetch.is_error = true;
                                self.mat_fetch.message = Some(e.to_string());
                            }
                        }
                    }
                }
            });
            ui.add(egui::TextEdit::multiline(&mut self.mat_fetch.raw).desired_rows(4).hint_text("Paste nyx TOML (toml), YAML (rii), JSON (aflow/mp), or JSONC (numbat)...").font(egui::TextStyle::Monospace).desired_width(f32::INFINITY));
            if let Some(msg) = &self.mat_fetch.message {
                if self.mat_fetch.is_error {
                    ui.colored_label(crate::theme::danger(ui.ctx()), msg);
                } else {
                    ui.weak(msg);
                }
            }
        });
    }

    fn spec_has_piezo_material(&self, spec: &ProblemSpec) -> bool {
        spec.materials.values().any(|assign| match assign {
            MaterialAssign::Named(n) | MaterialAssign::Oriented { material: n, .. } => self
                .engine
                .describe_material(n)
                .is_ok_and(|d| d["piezoelectric"] == true),
            MaterialAssign::Override {
                material,
                overrides,
                ..
            } => {
                overrides.contains_key("piezo_e")
                    || self
                        .engine
                        .describe_material(material)
                        .is_ok_and(|d| d["piezoelectric"] == true)
            }
            MaterialAssign::PropsTensor(m) => m.contains_key("piezo_e"),
            MaterialAssign::Props(m) => m.contains_key("piezo_e"),
        })
    }

    // ------------------------------------------------------------------ physics

    fn tab_physics(&mut self, ui: &mut Ui) {
        let ids: Vec<String> = self
            .engine
            .registry()
            .ids()
            .iter()
            .map(|s| s.to_string())
            .collect();
        let in_project: Vec<String> = self
            .engine
            .project()
            .physics
            .iter()
            .map(|s| s.physics.clone())
            .collect();
        self.tab_heading(ui, "Physics");
        let units = self.display_units();
        // in the window of the shell the physics are one dropdown of the toolbar (ADR 124); the classic window keeps the pills here
        let in_shell = self.shell.active();
        ui.horizontal_wrapped(|ui| {
            if in_shell {
                return;
            }
            let active = self.active();
            for id in &in_project {
                if ui
                    .selectable_label(
                        active.as_deref() == Some(id.as_str()),
                        RichText::new(self.physics_name(id)).strong(),
                    )
                    .clicked()
                {
                    self.cmd("set_active", json!({ "physics": id }));
                    self.picking = None;
                    self.rules_dirty = true;
                }
            }
            let free: Vec<&String> = ids.iter().filter(|i| !in_project.contains(i)).collect();
            if !free.is_empty() && in_project.len() < 3 {
                egui::ComboBox::from_id_salt("add_physics")
                    .selected_text("+ add physics")
                    .show_ui(ui, |ui| {
                        for id in free {
                            if ui.selectable_label(false, self.physics_name(id)).clicked() {
                                self.cmd("add_physics", json!({ "physics": id }));
                                self.cmd("set_active", json!({ "physics": id }));
                                self.rules_dirty = true;
                            }
                        }
                    });
            }
        });
        let Some(active) = self.active() else {
            ui.weak(if in_shell {
                "The project has no physics: add one from the Physics menu in the bar above."
            } else {
                "The project has no physics: add one above."
            });
            return;
        };
        let Some(physics) = self.engine.registry().get(&active) else {
            return;
        };
        let pname_badge = physics.name().to_string();
        let (kinds, opts) = (physics.bc_kinds(), physics.params());
        let Some(spec0) = self.engine.project().spec(&active).cloned() else {
            return;
        };
        let mut spec = spec0.clone();
        let (exports, imports) = (
            physics.study_exports(&spec.study.kind),
            physics.study_imports(&spec.study.kind),
        );
        ui.add_space(4.0);
        if !in_shell {
            ui.horizontal(|ui| {
                if ui
                    .small_button("remove this physics from the project")
                    .clicked()
                {
                    self.cmd("remove_physics", json!({ "physics": active }));
                    self.rules_dirty = true;
                }
            });
        }
        // Plain-language coupling notes using study_exports / study_imports (B10)
        if in_project.len() > 1 && !imports.is_empty() {
            let from: Vec<String> = imports
                .iter()
                .map(|i| human_coupling_role(&i.role).to_string())
                .collect();
            ui.weak(format!("Uses from other physics: {}.", from.join(", ")));
        }
        if in_project.len() > 1 && !exports.is_empty() {
            let to: Vec<String> = exports
                .iter()
                .map(|e| human_coupling_role(&e.role).to_string())
                .collect();
            ui.weak(format!("Provides to other physics: {}.", to.join(", ")));
        }
        if !opts.is_empty() {
            kit::shaded_section(
                ui,
                theme::SectionTone::Physics,
                "Physics Options",
                Some(&pname_badge),
                |ui| {
                    let region_names: Vec<String> = self
                        .material_regions()
                        .into_iter()
                        .map(|(b, _)| b)
                        .collect();
                    let mut hidden: Vec<&str> = Vec::new();
                    let mut hints: Vec<(&str, &str)> = Vec::new();
                    if active == "sms" {
                        let thermal = spec
                            .params
                            .get("thermal")
                            .and_then(Value::as_str)
                            .unwrap_or("off");
                        if thermal == "off" {
                            hidden.extend(["temperature", "t_ref"]);
                        } else if thermal == "imported" {
                            hidden.push("temperature");
                        }
                        let has_piezo = self.spec_has_piezo_material(&spec);
                        let piezo = spec
                            .params
                            .get("piezoelectric")
                            .and_then(Value::as_str)
                            .unwrap_or("auto");
                        if piezo == "auto" {
                            hints.push((
                                "piezoelectric",
                                if has_piezo {
                                    "auto → on (piezo material present)"
                                } else {
                                    "auto → off (no piezo material)"
                                },
                            ));
                        }
                        let piezo_active = piezo == "on" || (piezo == "auto" && has_piezo);
                        if !piezo_active {
                            hidden.push("u_domains");
                        }
                        let plane = spec
                            .params
                            .get("plane")
                            .and_then(Value::as_str)
                            .unwrap_or("strain");
                        if self.doc.dim() == 3 || plane == "strain" {
                            hidden.push("thickness");
                        }
                    }
                    let form_opts = FormOptions {
                        units,
                        available_regions: &region_names,
                        hidden: &hidden,
                        hints: &hints,
                        ..Default::default()
                    };
                    forms::param_form_grouped(
                        ui,
                        &format!("opt_{active}"),
                        &opts,
                        &mut spec.params,
                        &form_opts,
                    );
                },
            );
            ui.add_space(8.0);
        }
        let dim = self.doc.dim();
        let region_names: Vec<String> = self
            .material_regions()
            .into_iter()
            .map(|(b, _)| b)
            .collect();
        let mut remove_range: Option<std::ops::Range<usize>> = None;
        let mut dup_idx: Option<usize> = None;
        let mut pick: Option<Option<usize>> = None;
        let mut add_from_geom = false;
        let mut open_cond_picker = false;
        let bc_badge = format!("{}", spec.bcs.len());

        kit::shaded_section(
            ui,
            theme::SectionTone::Physics,
            "Boundary & Domain Conditions",
            Some(&bc_badge),
            |ui| {
                ui.horizontal_wrapped(|ui| {
            ui.weak("Assign each condition to a boundary or region name, or click Pick on mesh.");
            ui.menu_button("?", |ui| {
                ui.set_max_width(320.0);
                ui.label(RichText::new("Selector grammar").strong());
                ui.weak("• Named boundaries or regions: plate, core.top, air|core");
                ui.weak("• Geometric regions: outer, inner, plane(x = 0), extreme(+z), box([x0,z0], [x1,z1])");
                ui.weak("• Combine with & (and), | (or), ! (not), or id(N) for boundary #N");
                ui.weak("• Swept 3D ends: xmin/xmax, ymin/ymax, or zmin/zmax (matching sweep_axis)");
            })
            .response
            .on_hover_text("Selector syntax help");
        });

                // Helper closure-like block for drawing a single condition card at index `i`
                let mut idx = 0usize;
                while idx < spec.bcs.len() {
                    // Group contiguous PML conditions when 2 or more sit together (B7)
                    if spec.bcs[idx].kind == "pml" {
                        let start = idx;
                        let mut end = idx + 1;
                        while end < spec.bcs.len() && spec.bcs[end].kind == "pml" {
                            end += 1;
                        }
                        if end - start >= 2 {
                            let count = end - start;
                            let strengths: Vec<f64> = spec.bcs[start..end]
                                .iter()
                                .map(|bc| {
                                    bc.params
                                        .get("strength")
                                        .and_then(Value::as_f64)
                                        .unwrap_or(3.0)
                                })
                                .collect();
                            let orders: Vec<f64> = spec.bcs[start..end]
                                .iter()
                                .map(|bc| {
                                    bc.params
                                        .get("order")
                                        .and_then(Value::as_f64)
                                        .unwrap_or(2.0)
                                })
                                .collect();
                            let all_auto = spec.bcs[start..end]
                                .iter()
                                .all(|bc| bc.params.get("auto_scale") == Some(&json!(true)));
                            let s0 = strengths[0];
                            let o0 = orders[0];
                            let same_s = strengths.iter().all(|&s| (s - s0).abs() < 1e-9);
                            let same_o = orders.iter().all(|&o| (o - o0).abs() < 1e-9);
                            let summary = if all_auto {
                                format!("PML on {count} faces · auto-scaled")
                            } else {
                                let s_txt = if same_s {
                                    format!("strength {}", format_clean_tick(s0))
                                } else {
                                    "mixed strength".into()
                                };
                                let o_txt = if same_o {
                                    format!("order {}", format_clean_tick(o0))
                                } else {
                                    "mixed order".into()
                                };
                                format!("PML on {count} faces · {s_txt} · {o_txt}")
                            };

                            ui.group(|ui| {
                                ui.horizontal(|ui| {
                                    ui.label(RichText::new(summary).strong());
                                    if ui.small_button("Remove all").clicked() {
                                        remove_range = Some(start..end);
                                    }
                                });
                                ui.horizontal_wrapped(|ui| {
                                    for j in start..end {
                                        kit::readonly_chip(ui, &spec.bcs[j].on);
                                    }
                                });
                                if let Some(pml_desc) = kinds.iter().find(|k| k.kind == "pml") {
                                    let mut shared = spec.bcs[start].params.clone();
                                    let before = shared.clone();
                                    let hidden = pml_hidden_fields(&shared, dim);
                                    let form_opts = FormOptions {
                                        units,
                                        available_regions: &region_names,
                                        hidden: &hidden,
                                        ..Default::default()
                                    };
                                    ui.label(
                                        RichText::new("Edit all")
                                            .small()
                                            .color(theme::muted(ui.ctx())),
                                    );
                                    forms::param_form_grouped(
                                        ui,
                                        &format!("pml_group_{active}_{start}"),
                                        &pml_desc.params,
                                        &mut shared,
                                        &form_opts,
                                    );
                                    if shared != before {
                                        if let (Some(new_obj), Some(old_obj)) =
                                            (shared.as_object(), before.as_object())
                                        {
                                            for (k, v) in new_obj {
                                                if old_obj.get(k) != Some(v) {
                                                    for j in start..end {
                                                        if !spec.bcs[j].params.is_object() {
                                                            spec.bcs[j].params = Value::Object(
                                                                serde_json::Map::new(),
                                                            );
                                                        }
                                                        spec.bcs[j]
                                                            .params
                                                            .as_object_mut()
                                                            .expect("object")
                                                            .insert(k.clone(), v.clone());
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                                egui::CollapsingHeader::new(format!(
                                    "Per-face overrides ({count})"
                                ))
                                .id_salt(("pml_overrides", &active, start))
                                .default_open(false)
                                .show(ui, |ui| {
                                    for j in start..end {
                                        let kind = kinds
                                            .iter()
                                            .find(|k| k.kind == spec.bcs[j].kind)
                                            .cloned();
                                        ui.group(|ui| {
                                            ui.horizontal(|ui| {
                                                ui.label(
                                                    RichText::new(format!("{}", j + 1)).strong(),
                                                );
                                                ui.label(&spec.bcs[j].on);
                                                if ui
                                                    .small_button("✕")
                                                    .on_hover_text("remove this PML face")
                                                    .clicked()
                                                {
                                                    remove_range = Some(j..j + 1);
                                                }
                                            });
                                            if let Some(e) = self.rule_errors.get(&j) {
                                                ui.colored_label(theme::danger(ui.ctx()), e);
                                            }
                                            if let Some(k) = &kind {
                                                let hidden =
                                                    pml_hidden_fields(&spec.bcs[j].params, dim);
                                                let form_opts = FormOptions {
                                                    units,
                                                    available_regions: &region_names,
                                                    hidden: &hidden,
                                                    ..Default::default()
                                                };
                                                forms::param_form_grouped(
                                                    ui,
                                                    &format!("bc_{active}_{j}"),
                                                    &k.params,
                                                    &mut spec.bcs[j].params,
                                                    &form_opts,
                                                );
                                            }
                                        });
                                    }
                                });
                            });
                            idx = end;
                            continue;
                        }
                    }

                    let i = idx;
                    let kind = kinds.iter().find(|k| k.kind == spec.bcs[i].kind).cloned();
                    let is_boundary = kind.as_ref().is_none_or(|k| k.applies == Applies::Boundary);
                    let has_mesh = self.doc.mesh.is_some();
                    let is_picking_this = self.picking == Some(i);
                    let on_snap = spec.bcs[i].on.clone();
                    let bc_card = ui
                .group(|ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(format!("{}", i + 1)).strong());
                        let shown = kind.as_ref().map(|k| k.name.clone()).unwrap_or_else(|| spec.bcs[i].kind.clone());
                        egui::ComboBox::from_id_salt(format!("bc_kind_{active}_{i}")).selected_text(shown).show_ui(ui, |ui| {
                            for k in &kinds {
                                let reason = bc_compatibility_reason(&active, &spec.study.kind, dim, &k.kind);
                                let r = ui.add_enabled(reason.is_none(), egui::Button::selectable(spec.bcs[i].kind == k.kind, &k.name));
                                if let Some(why) = reason {
                                    r.on_disabled_hover_text(why);
                                } else if r.clicked() && spec.bcs[i].kind != k.kind {
                                    spec.bcs[i].kind = k.kind.clone();
                                    spec.bcs[i].params = Value::Null;
                                    forms::fill_required(&k.params, &mut spec.bcs[i].params);
                                }
                            }
                        });
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.spacing_mut().item_spacing.x = 4.0;
                            if kit::icon_button(
                                ui,
                                ("bc_rm", &active, i),
                                crate::icons::Icon::Trash,
                                "Remove condition",
                                true,
                                true,
                            )
                            .activated
                            {
                                remove_range = Some(i..i + 1);
                            }
                            let bc_tray_key = format!("bc_{active}_{i}");
                            kit::row_overflow_button(ui, &bc_tray_key, "Condition actions");
                        });
                    });
                if kit::is_row_tray_open(ui.ctx(), &format!("bc_{active}_{i}")) {
                    kit::show_row_tray(ui, ("bc_tray", &active, i), |ui| {
                        if kit::tray_button(ui, "Duplicate condition", true, false).activated {
                            dup_idx = Some(i);
                        }
                        if is_boundary
                            && has_mesh
                            && kit::tray_button(
                                ui,
                                if is_picking_this {
                                    "Stop picking"
                                } else {
                                    "Pick on mesh"
                                },
                                true,
                                false,
                            )
                            .activated
                        {
                            pick = Some(if is_picking_this { None } else { Some(i) });
                        }
                        if !on_snap.trim().is_empty()
                            && kit::tray_button(ui, "Copy selector", true, false).activated
                        {
                            ui.ctx().copy_text(on_snap.clone());
                        }
                        if kit::tray_button(ui, "Remove condition", true, true).activated {
                            remove_range = Some(i..i + 1);
                        }
                    });
                }
                if let Some(k) = &kind {
                    if !k.doc.is_empty() {
                        ui.weak(&k.doc);
                    }
                }
                let last_valid_id = ui.make_persistent_id(("bc_last_valid_on", &active, i));
                if !self.rule_errors.contains_key(&i) && !spec.bcs[i].on.trim().is_empty() {
                    ui.ctx().data_mut(|d| d.insert_temp(last_valid_id, spec.bcs[i].on.clone()));
                }
                ui.horizontal(|ui| {
                    ui.label("on");
                    let on_resp = ui.add(
                        egui::TextEdit::singleline(&mut spec.bcs[i].on)
                            .id(ui.make_persistent_id(("bc_on", &active, i)))
                            .desired_width(220.0)
                            .hint_text("selector, boundary or region name"),
                    );
                    if on_resp.triple_clicked() {
                        select_all_text(ui.ctx(), on_resp.id, &spec.bcs[i].on);
                    }
                    let is_boundary = kind.as_ref().is_none_or(|k| k.applies == Applies::Boundary);
                    if is_boundary && self.doc.mesh.is_some() {
                        let on = self.picking == Some(i);
                        if ui.selectable_label(on, "Pick on mesh").on_hover_text("Click boundaries in the viewport; the simplest selector that picks them is written here.").clicked() {
                            pick = Some(if on { None } else { Some(i) });
                        }
                    }
                });
                match self.rule_errors.get(&i) {
                    Some(e) => {
                        ui.colored_label(theme::danger(ui.ctx()), e);
                        if let Some(prev_valid) = ui.ctx().data(|d| d.get_temp::<String>(last_valid_id)) {
                            if prev_valid != spec.bcs[i].on {
                                ui.horizontal(|ui| {
                                    ui.weak(format!("Last valid: {prev_valid}"));
                                    if ui.small_button("Revert").clicked() {
                                        spec.bcs[i].on = prev_valid;
                                    }
                                });
                            }
                        }
                    }
                    None => {
                        if let Some(l) = self.bc_labels.get(i).filter(|l| !l.is_empty()) {
                            ui.weak(format!("{} boundary number(s): {:?}", l.len(), l));
                        }
                    }
                }
                if let Some(k) = &kind {
                    let hidden = if k.kind == "pml" {
                        pml_hidden_fields(&spec.bcs[i].params, dim)
                    } else {
                        vec![]
                    };
                    let form_opts = FormOptions {
                        units,
                        available_regions: &region_names,
                        hidden: &hidden,
                        ..Default::default()
                    };
                    forms::param_form_grouped(ui, &format!("bc_{active}_{i}"), &k.params, &mut spec.bcs[i].params, &form_opts);
                }
                if self.picking == Some(i) {
                    if !self.picked.is_empty() {
                        let plist: Vec<String> = self.picked.iter().map(|l| format!("#{l}")).collect();
                        ui.weak(format!("Picked: {}", plist.join(", ")));
                    } else {
                        ui.weak("Click boundaries in the viewport to select them.");
                    }
                    if !self.suggestions.is_empty() {
                        ui.weak("Matching selectors (active highlighted):");
                        ui.horizontal_wrapped(|ui| {
                            for s in self.suggestions.clone() {
                                let is_cur = spec.bcs[i].on.trim() == s.trim();
                                if kit::pill(ui, is_cur, &s).clicked() {
                                    spec.bcs[i].on = s;
                                }
                            }
                        });
                    } else if !self.picked.is_empty() {
                        // Union fallback when no single atomic selector matches the multi-picked set
                        let fallback = if let Some(model) = &self.doc.model {
                            let parts: Vec<String> = self
                                .picked
                                .iter()
                                .map(|&lbl| model.suggest(&[lbl]).into_iter().next().unwrap_or_else(|| format!("id({lbl})")))
                                .collect();
                            parts.join(" | ")
                        } else {
                            self.picked.iter().map(|l| format!("id({l})")).collect::<Vec<_>>().join(" | ")
                        };
                        ui.horizontal_wrapped(|ui| {
                            ui.weak("No single selector matches; use combined:");
                            if ui.small_button(&fallback).clicked() {
                                spec.bcs[i].on = fallback;
                            }
                        });
                    }
                }
            })
            .response;
                    bc_card.container_context_menu(|ui| {
                        if ui.button("Duplicate condition").clicked() {
                            dup_idx = Some(i);
                            ui.close();
                        }
                        if is_boundary
                            && has_mesh
                            && ui
                                .button(if is_picking_this {
                                    "Stop picking"
                                } else {
                                    "Pick on mesh"
                                })
                                .clicked()
                        {
                            pick = Some(if is_picking_this { None } else { Some(i) });
                            ui.close();
                        }
                        if !on_snap.trim().is_empty() && ui.button("Copy selector").clicked() {
                            ui.ctx().copy_text(on_snap.clone());
                            ui.close();
                        }
                        ui.separator();
                        if ui.button("Remove condition").clicked() {
                            remove_range = Some(i..i + 1);
                            ui.close();
                        }
                    });
                    idx += 1;
                }
                if let Some(di) = dup_idx {
                    if let Some(c) = spec.bcs.get(di).cloned() {
                        spec.bcs.insert(di + 1, c);
                    }
                }
                if let Some(range) = remove_range {
                    let pick_in_range = self.picking.is_some_and(|p| range.contains(&p));
                    spec.bcs.drain(range);
                    if pick_in_range {
                        self.picking = None;
                    }
                }
                if let Some(p) = pick {
                    self.picking = p;
                    if let Some(i) = p {
                        self.show_results = false;
                        self.show_numbers = true;
                        self.picked = self.bc_labels.get(i).cloned().unwrap_or_default();
                        self.picked.sort();
                        self.picked.dedup();
                        self.suggestions = self
                            .doc
                            .model
                            .as_ref()
                            .map(|m| m.suggest(&self.picked))
                            .unwrap_or_default();
                    } else {
                        self.picked.clear();
                        self.suggestions.clear();
                    }
                }

                // Default outer walls info row for EM waves when no outer boundary condition is assigned (P2)
                if active == "ems" {
                    let has_outer_bc = spec.bcs.iter().any(|bc| {
                        matches!(
                            bc.kind.as_str(),
                            "pec"
                                | "pmc"
                                | "pml"
                                | "periodic"
                                | "surface_impedance"
                                | "waveport"
                                | "diffraction_port"
                        )
                    });
                    if !has_outer_bc {
                        ui.add_space(4.0);
                        ui.horizontal_wrapped(|ui| {
                            ui.weak("Outer walls default to PEC (perfect electric conductor).");
                            if ui.small_button("Add PMC on outer").clicked() {
                                spec.bcs.push(nyx_engine::facade::physics::BcSpec {
                                    on: "outer".into(),
                                    kind: "pmc".into(),
                                    params: Value::Null,
                                });
                            }
                        });
                    }
                }

                let has_geom_pml = self.geom_edit.features.iter().any(|f| {
                    !f.suppressed && matches!(f.op, nyx_engine::facade::geom::model::Op::Pml { .. })
                });
                let supports_pml_bc = kinds
                    .iter()
                    .any(|k| matches!(k.kind.as_str(), "pml" | "infinite_element"));
                let cond_picker_on = matches!(
                    &self.active_picker().open,
                    Some(crate::picker::PickerKind::ConditionKind { physics_id }) if physics_id == &active
                );
                if !kinds.is_empty() {
                    ui.add_space(4.0);
                    ui.horizontal_wrapped(|ui| {
                if ui
                    .selectable_label(cond_picker_on, "+ add condition")
                    .on_hover_text("Open condition catalog in the third selection sidebar")
                    .clicked()
                {
                    open_cond_picker = true;
                }
                if has_geom_pml
                    && supports_pml_bc
                    && ui
                        .button("Add PML Conditions from Geometry")
                        .on_hover_text("Automatically create or update absorbing conditions for every PML domain in the geometry, jointly auto-calibrated from study wavelengths.")
                        .clicked()
                {
                    add_from_geom = true;
                }
            });
                }
                let incompat = incompatible_bcs(&active, &spec.study.kind, &spec.bcs);
                if !incompat.is_empty() {
                    ui.add_space(4.0);
                    crate::kit::shaded_section(
                        ui,
                        theme::SectionTone::Warning,
                        "Incompatible Boundary Conditions",
                        Some(&spec.study.kind),
                        |ui| {
                            for (_, msg) in &incompat {
                                ui.weak(msg);
                            }
                            if ui.button("Remove incompatible conditions").clicked() {
                                let bad: std::collections::BTreeSet<usize> =
                                    incompat.iter().map(|(idx, _)| *idx).collect();
                                let mut idx = 0usize;
                                spec.bcs.retain(|_| {
                                    let keep = !bad.contains(&idx);
                                    idx += 1;
                                    keep
                                });
                                self.rules_dirty = true;
                            }
                        },
                    );
                }
            },
        );
        if spec != spec0 {
            self.set_problem(&active, &spec);
        }
        if open_cond_picker {
            self.open_picker(
                ui.ctx(),
                crate::picker::PickerKind::ConditionKind {
                    physics_id: active.clone(),
                },
            );
        }
        if add_from_geom && self.push_edits() {
            self.cmd(
                "add_pml_conditions",
                json!({ "physics": active, "auto_scale": true }),
            );
            self.rules_dirty = true;
        }
    }

    // ------------------------------------------------------------------ study

    fn tab_study(&mut self, ui: &mut Ui) {
        let Some(active) = self.active() else {
            ui.heading("Study");
            ui.weak("The project has no physics: add one in the Physics tab.");
            return;
        };

        // Surface active solver / mesh guardrails cleanly at top of Study with one-click fixes
        let study_guardrails: Vec<crate::calm::Guardrail> =
            crate::calm::detect_guardrails_app(self)
                .into_iter()
                .filter(|g| matches!(g.id, "INC-03" | "MEM-GATE" | "Z-COARSEN" | "PARKED"))
                .collect();
        let mut pending_fix = None;
        for g in &study_guardrails {
            let tone = if g.severity == crate::calm::GuardrailSeverity::Blocking {
                theme::SectionTone::Blocking
            } else {
                theme::SectionTone::Warning
            };
            let badge = if g.severity == crate::calm::GuardrailSeverity::Blocking {
                "Blocking"
            } else {
                "Advisory"
            };
            kit::shaded_section(ui, tone, g.id, Some(badge), |ui| {
                ui.label(RichText::new(&g.title).strong().size(12.5));
                ui.label(kit::muted(ui, &g.detail).size(12.0));
                ui.add_space(4.0);
                if kit::secondary_accent(ui, g.fix_label).clicked() {
                    pending_fix = Some(g.fix);
                }
            });
            ui.add_space(6.0);
        }
        if let Some(fix) = pending_fix {
            crate::calm::apply_guardrail_fix_app(self, fix);
        }

        let Some(physics) = self.engine.registry().get(&active) else {
            return;
        };
        let studies = physics.studies();
        let Some(spec0) = self.engine.project().spec(&active).cloned() else {
            return;
        };
        let mut spec: ProblemSpec = spec0.clone();
        let units = self.display_units();
        let dim = self.doc.dim();

        let study_title = fmt::human_study_name(&active, &spec.study.kind);
        self.tab_heading(ui, &study_title);
        let order_badge = format!("P{}", spec.order);

        kit::shaded_section(
            ui,
            theme::SectionTone::Study,
            &study_title,
            Some(&order_badge),
            |ui| {
                // Clean study-mode dropdown replacing wrapped pills, disabling incompatible dimensions (B8, H1, J6, O5)
                let current_label = studies
                    .iter()
                    .find(|s| s.kind == spec.study.kind)
                    .map(|s| study_display_name(&active, s))
                    .unwrap_or_else(|| study_title.clone());
                let mut next_study: Option<String> = None;
                ui.horizontal(|ui| {
                    ui.label("Study mode");
                    egui::ComboBox::from_id_salt(("study_mode_sel", &active))
                        .selected_text(&current_label)
                        .width(240.0)
                        .show_ui(ui, |ui| {
                            for s in &studies {
                                let runs_here = match s.dims {
                                    nyx_engine::facade::physics::Dims::Two => dim == 2,
                                    nyx_engine::facade::physics::Dims::Three => dim == 3,
                                    nyx_engine::facade::physics::Dims::Both => true,
                                };
                                let disp = study_display_name(&active, s);
                                let item_txt = if runs_here {
                                    disp
                                } else {
                                    let need = match s.dims {
                                        nyx_engine::facade::physics::Dims::Three => "Needs 3D mesh",
                                        nyx_engine::facade::physics::Dims::Two => {
                                            "Needs 2D section"
                                        }
                                        nyx_engine::facade::physics::Dims::Both => "",
                                    };
                                    format!("{disp} ({need})")
                                };
                                let resp = ui.add_enabled(
                                    runs_here,
                                    egui::Button::selectable(spec.study.kind == s.kind, item_txt),
                                );
                                if !runs_here {
                                    resp.on_disabled_hover_text(match s.dims {
                                        nyx_engine::facade::physics::Dims::Three => {
                                            "This study requires a 3D mesh."
                                        }
                                        nyx_engine::facade::physics::Dims::Two => {
                                            "This study requires a 2D cross-section."
                                        }
                                        nyx_engine::facade::physics::Dims::Both => "",
                                    });
                                } else if resp.clicked() && spec.study.kind != s.kind {
                                    next_study = Some(s.kind.clone());
                                }
                            }
                        });
                });
                if let Some(nk) = next_study {
                    if let Some(ns) = studies.iter().find(|s| s.kind == nk) {
                        self.study_params_cache.insert(
                            (active.clone(), spec.study.kind.clone()),
                            spec.study.params.clone(),
                        );
                        spec.study.kind = ns.kind.clone();
                        spec.study.params = self
                            .study_params_cache
                            .remove(&(active.clone(), ns.kind.clone()))
                            .unwrap_or(Value::Null);
                        forms::fill_study_defaults(&ns.kind, &ns.params, &mut spec.study.params);
                    }
                }

                if let Some(s) = studies.iter().find(|s| s.kind == spec.study.kind) {
                    if s.kind == "driven"
                        && spec.study.params.get("f_min").is_none()
                        && spec.study.params.get("f_max").is_none()
                        && spec.study.params.get("freqs_hz").is_none()
                    {
                        forms::fill_study_defaults(&s.kind, &s.params, &mut spec.study.params);
                    }
                    // Concise description + "More ⓘ" popover when verbose (> 180 chars) (W3)
                    if s.doc.chars().count() > 180 {
                        let first_sent = s
                            .doc
                            .split_once(". ")
                            .map(|(a, _)| format!("{a}."))
                            .unwrap_or_else(|| fmt::ellipsize(&s.doc, 160));
                        ui.horizontal_wrapped(|ui| {
                            ui.add(egui::Label::new(RichText::new(first_sent).weak()).wrap());
                            ui.menu_button("More ⓘ", |ui| {
                                ui.set_max_width(340.0);
                                ui.add(egui::Label::new(&s.doc).wrap());
                            });
                        });
                    } else if !s.doc.is_empty() {
                        ui.add(egui::Label::new(RichText::new(&s.doc).weak()).wrap());
                    }

                    let runs_here = match s.dims {
                        nyx_engine::facade::physics::Dims::Two => dim == 2,
                        nyx_engine::facade::physics::Dims::Three => dim == 3,
                        nyx_engine::facade::physics::Dims::Both => true,
                    };
                    if !runs_here {
                        ui.colored_label(
                            theme::activity_text(ui.ctx()),
                            format!(
                                "This study runs on a {}D mesh; the model on show is {}D.",
                                if dim == 2 { 3 } else { 2 },
                                dim
                            ),
                        );
                    }

                    // Axisymmetric x < 0 warning (W3)
                    if dim == 2
                        && matches!(
                            s.kind.as_str(),
                            "axisymmetric_eigenfrequency" | "axisymmetric_modes"
                        )
                    {
                        let min_x = self
                            .geom_ui
                            .preview
                            .as_ref()
                            .map(|p| p.bbox.0[0] as f64)
                            .or_else(|| self.doc.view.as_ref().map(|v| v.bbox.0[0] as f64))
                            .or_else(|| self.cached_geom_min_x());
                        if min_x.is_some_and(|x| x < -1e-9) {
                            kit::card(
                                ui,
                                theme::warm(ui.ctx()),
                                theme::activity_text(ui.ctx()),
                                8,
                                |ui| {
                                    ui.label(
                            RichText::new("Geometry extends into x < 0 — axisymmetric studies require r ≥ 0.")
                                .color(theme::activity_text(ui.ctx())),
                        );
                                    ui.weak(
                                        "Use r-z half plane (shift or trim geometry so x ≥ 0).",
                                    );
                                },
                            );
                        }
                    }

                    // Prerequisite checklist for Solid "Piezoelectric sweep (Y/Z/S)" (O5)
                    if active == "sms" && s.kind == "driven" {
                        let has_piezo = self.spec_has_piezo_material(&spec);
                        let has_terminal = spec.bcs.iter().any(|bc| {
                            bc.kind == "terminal"
                                || (bc.kind == "conductor"
                                    && bc.params.get("role").and_then(Value::as_str)
                                        == Some("terminal"))
                        });
                        kit::card(
                            ui,
                            theme::raised(ui.ctx()),
                            theme::line(ui.ctx()),
                            8,
                            |ui| {
                                ui.label(RichText::new("Prerequisites").small().strong());
                                ui.horizontal(|ui| {
                                    kit::glyph(
                                        ui,
                                        if has_piezo {
                                            kit::State::Done
                                        } else {
                                            kit::State::Waiting
                                        },
                                    );
                                    ui.label("Piezoelectric material assigned");
                                });
                                ui.horizontal(|ui| {
                                    kit::glyph(
                                        ui,
                                        if has_terminal {
                                            kit::State::Done
                                        } else {
                                            kit::State::Waiting
                                        },
                                    );
                                    ui.label("Electrical terminal boundary condition(s)");
                                });
                            },
                        );
                        ui.add_space(4.0);
                    }

                    // Unified Wavelength | Frequency | Photon energy switcher for freq / f_search (B5, E2, O4)
                    let mut hidden_study_params: Vec<&str> = Vec::new();
                    let freq_param = s
                        .params
                        .iter()
                        .find(|d| matches!(d.name.as_str(), "freq" | "f_search") && d.unit == "Hz");
                    let is_optical_ems = active == "ems"
                        && matches!(
                            s.kind.as_str(),
                            "modes"
                                | "axisymmetric_modes"
                                | "bloch"
                                | "eme"
                                | "nonlinear_modes"
                                | "nonlinear_driven"
                        );
                    if let Some(fd) = freq_param {
                        hidden_study_params.push(fd.name.as_str());
                        const C0: f64 = 299_792_458.0;
                        const H_EV_S: f64 = 4.135_667_696e-15;
                        let mode_id = ui.make_persistent_id(("freq_input_mode", &active, &s.kind));
                        let default_mode = if is_optical_ems {
                            FreqInputMode::Wavelength
                        } else {
                            FreqInputMode::Frequency
                        };
                        let mut fmode = ui
                            .ctx()
                            .data(|d| d.get_temp::<FreqInputMode>(mode_id).unwrap_or(default_mode));
                        let default_f = forms::default_value(fd).as_f64().unwrap_or(193.414e12);
                        let cur_f = spec
                            .study
                            .params
                            .get(&fd.name)
                            .and_then(Value::as_f64)
                            .unwrap_or(default_f);

                        ui.horizontal_wrapped(|ui| {
                            ui.label(RichText::new(&fd.label).strong());
                            for (m, lbl) in [
                                (FreqInputMode::Wavelength, "Wavelength"),
                                (FreqInputMode::Frequency, "Frequency"),
                                (FreqInputMode::PhotonEnergy, "Photon energy"),
                            ] {
                                if kit::pill(ui, fmode == m, lbl).clicked() {
                                    fmode = m;
                                }
                            }
                        });
                        ui.ctx().data_mut(|d| d.insert_temp(mode_id, fmode));

                        ui.horizontal_wrapped(|ui| {
                            let ensure_obj = |p: &mut Value| {
                                if !p.is_object() {
                                    *p = Value::Object(serde_json::Map::new());
                                }
                            };
                            match fmode {
                                FreqInputMode::Frequency => {
                                    ui.label("f [Hz]");
                                    let mut f_val = cur_f;
                                    if num_id(
                                        ui,
                                        ("study_f_hz", &active, &s.kind, &fd.name),
                                        &mut f_val,
                                    )
                                    .changed()
                                        && f_val >= 0.0
                                        && f_val.is_finite()
                                    {
                                        ensure_obj(&mut spec.study.params);
                                        spec.study.params[&fd.name] = json!(f_val);
                                    }
                                }
                                FreqInputMode::Wavelength => {
                                    ui.label("λ₀ [m]");
                                    let lam0 = if cur_f > 0.0 && cur_f.is_finite() {
                                        C0 / cur_f
                                    } else {
                                        C0 / 193.414e12
                                    };
                                    let mut lam = lam0;
                                    if num_id(
                                        ui,
                                        ("study_lambda0", &active, &s.kind, &fd.name),
                                        &mut lam,
                                    )
                                    .changed()
                                        && lam > 0.0
                                        && lam.is_finite()
                                    {
                                        ensure_obj(&mut spec.study.params);
                                        spec.study.params[&fd.name] = json!(C0 / lam);
                                    }
                                }
                                FreqInputMode::PhotonEnergy => {
                                    ui.label("E [eV]");
                                    let e0 = if cur_f > 0.0 && cur_f.is_finite() {
                                        cur_f * H_EV_S
                                    } else {
                                        0.8
                                    };
                                    let mut ev = e0;
                                    if num_id(ui, ("study_ev", &active, &s.kind, &fd.name), &mut ev)
                                        .changed()
                                        && ev > 0.0
                                        && ev.is_finite()
                                    {
                                        ensure_obj(&mut spec.study.params);
                                        spec.study.params[&fd.name] = json!(ev / H_EV_S);
                                    }
                                }
                            }
                        });
                        if cur_f > 0.0 && cur_f.is_finite() {
                            let lam_s = fmt::length_with(C0 / cur_f, units.length);
                            let freq_s = fmt::freq_with(cur_f, units.frequency);
                            let ev_s = fmt::si(cur_f * H_EV_S, "eV");
                            ui.weak(format!("f = {freq_s}  ·  λ₀ = {lam_s}  ·  hν = {ev_s}"));
                        } else if fd.name == "f_search" && cur_f == 0.0 {
                            ui.weak("0 Hz finds the lowest modes");
                        }
                        if is_optical_ems && cur_f > 0.0 && cur_f < 1e9 {
                            ui.label(
                        RichText::new("Frequency is below 1 GHz — optical modes are typically 100–500 THz (e.g. 193.4 THz or 1550 nm).")
                            .small()
                            .color(theme::activity_text(ui.ctx())),
                    );
                        }
                    }

                    // Basic / Advanced grouping & sanity warnings for study params (B2, L5, O4, O5)
                    let region_names: Vec<String> = self
                        .material_regions()
                        .into_iter()
                        .map(|(b, _)| b)
                        .collect();
                    let sanity_warn = |name: &str, v: f64| -> Option<String> {
                        if is_optical_ems
                            && matches!(name, "freq" | "f_search" | "f0")
                            && v > 0.0
                            && v < 1e9
                        {
                            Some(
                                "Below 1 GHz — check units for optical range (typically THz / nm)."
                                    .into(),
                            )
                        } else {
                            None
                        }
                    };

                    let (adv_fields, adv_title, adv_summary): (&[&str], &str, Option<String>) =
                        if active == "dfs" && s.kind == "electrostatic" {
                            let passes = spec
                                .study
                                .params
                                .get("adapt_passes")
                                .and_then(Value::as_i64)
                                .unwrap_or(1);
                            let tol = spec
                                .study
                                .params
                                .get("adapt_rel_tol")
                                .and_then(Value::as_f64)
                                .unwrap_or(1e-3);
                            let sum = if passes <= 1 {
                                format!("Adaptive off (1 pass), tol {tol:.0e}")
                            } else {
                                format!("Adaptive, {passes} passes, tol {tol:.0e}")
                            };
                            (
                                &[
                                    "richardson",
                                    "adapt_passes",
                                    "adapt_rel_tol",
                                    "adapt_min_converged_passes",
                                    "adapt_growth",
                                    "adapt_mode",
                                    "adapt_estimator",
                                    "flux_bounds",
                                ],
                                "Advanced: adaptivity",
                                Some(sum),
                            )
                        } else if matches!(active.as_str(), "sms" | "ems") && s.kind == "driven" {
                            let prom_tol = spec
                                .study
                                .params
                                .get("prom_tol")
                                .and_then(Value::as_f64)
                                .unwrap_or(1e-3);
                            let max_hdm = spec
                                .study
                                .params
                                .get("max_hdm_solves")
                                .and_then(Value::as_i64)
                                .unwrap_or(16);
                            let solver = spec
                                .study
                                .params
                                .get("solver")
                                .and_then(Value::as_str)
                                .unwrap_or("auto");
                            let sum = if prom_tol <= 0.0 {
                                format!("PROM off (full HDM), {solver} solver")
                            } else {
                                format!(
                                    "PROM tol {prom_tol:.0e}, max {max_hdm} HDM, {solver} solver"
                                )
                            };
                            (
                                &[
                                    "prom_tol",
                                    "max_hdm_solves",
                                    "strict_prom_tol",
                                    "seed_freqs_hz",
                                    "solver",
                                    "blr_tol",
                                ],
                                "Advanced: model order reduction",
                                Some(sum),
                            )
                        } else {
                            (&[], "Advanced", None)
                        };

                    let form_opts = FormOptions {
                        units,
                        available_regions: &region_names,
                        advanced: adv_fields,
                        advanced_title: adv_title,
                        advanced_summary: adv_summary,
                        hidden: &hidden_study_params,
                        hints: &[],
                        sanity_warn: Some(&sanity_warn),
                    };
                    forms::param_form_grouped(
                        ui,
                        &format!("study_{active}_{}", s.kind),
                        &s.params,
                        &mut spec.study.params,
                        &form_opts,
                    );
                }

                let incompat = incompatible_bcs(&active, &spec.study.kind, &spec.bcs);
                if !incompat.is_empty() {
                    ui.add_space(4.0);
                    crate::kit::shaded_section(
                        ui,
                        theme::SectionTone::Warning,
                        "Incompatible Boundary Conditions",
                        Some(&spec.study.kind),
                        |ui| {
                            for (_, msg) in &incompat {
                                ui.weak(msg);
                            }
                            if ui.button("Remove incompatible conditions").clicked() {
                                let bad: std::collections::BTreeSet<usize> =
                                    incompat.iter().map(|(idx, _)| *idx).collect();
                                let mut idx = 0usize;
                                spec.bcs.retain(|_| {
                                    let keep = !bad.contains(&idx);
                                    idx += 1;
                                    keep
                                });
                                self.rules_dirty = true;
                            }
                        },
                    );
                }
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    ui.label("element order");
                    let mut o = spec.order;
                    for v in [1u8, 2] {
                        ui.selectable_value(&mut o, v, format!("P{v}"));
                    }
                    spec.order = o;
                });
                ui.weak("Options of the physics (plane stress or strain, solver, ...) are in the Conditions tab.");
            },
        );

        ui.add_space(8.0);
        let study_cat = classify_study(&active, &spec.study.kind);
        let conv_blurb = match study_cat {
            StudyCategory::Eigenvalue => "Solves again on a finer mesh and compares eigenmodes and scalars. Do this before you trust a number.",
            StudyCategory::Driven => "Solves again on a finer mesh and compares port parameters, transmission and field scalars. Do this before you trust a number.",
            StudyCategory::ScalarField => "Solves again on a finer mesh and compares global field functionals and boundary scalars. Do this before you trust a number.",
        };
        let allow_log_spd = active == "dfs" && spec.study.kind == "electrostatic";
        if !allow_log_spd && self.conv_extrapolate == "richardson_log_spd" {
            self.conv_extrapolate = "none".into();
        }
        if study_cat != StudyCategory::Eigenvalue {
            self.conv_match = "index".into();
        }
        let mut start = false;
        kit::shaded_section(
            ui,
            theme::SectionTone::Verification,
            "Mesh Convergence & VVUQ",
            None,
            |ui| {
                ui.weak(conv_blurb);
                let v_info = self.validated_of(&active);
                let not_affordable =
                    v_info.state == nyx_engine::validated::Validation::NotAffordable;
                let can_check = self.job_kind != Some(crate::app::JobKind::Open) && !not_affordable;
                ui.horizontal_wrapped(|ui| {
                ui.label("finer by");
                num_id(ui, "conv_f", &mut self.conv_factor);
                ui.label("tolerance");
                num_id(ui, "conv_tol", &mut self.conv_tol);
                let check_btn = ui.add_enabled(
                    can_check,
                    egui::Button::new(if self.busy.is_some() { "Queue convergence check" } else { "Check convergence" }),
                );
                let check_btn = if not_affordable {
                    check_btn.on_disabled_hover_text("Mesh refinement check is not affordable at the current problem size; raise limits or coarsen the mesh.")
                } else {
                    check_btn
                };
                start = check_btn.clicked();
            });
                ui.horizontal_wrapped(|ui| {
                    ui.label("grids");
                    ui.selectable_value(&mut self.conv_grids, 2, "2");
                    ui.selectable_value(&mut self.conv_grids, 3, "3 (GCI)");
                    if study_cat == StudyCategory::Eigenvalue {
                        ui.label("match");
                        egui::ComboBox::from_id_salt("conv_match")
                            .selected_text(self.conv_match.as_str())
                            .show_ui(ui, |ui| {
                                ui.selectable_value(&mut self.conv_match, "index".into(), "index");
                                ui.selectable_value(
                                    &mut self.conv_match,
                                    "nearest".into(),
                                    "nearest",
                                );
                            });
                    }
                    ui.label("extrapolate");
                    egui::ComboBox::from_id_salt("conv_extrap")
                        .selected_text(self.conv_extrapolate.as_str())
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut self.conv_extrapolate, "none".into(), "none");
                            if allow_log_spd {
                                ui.selectable_value(
                                    &mut self.conv_extrapolate,
                                    "richardson_log_spd".into(),
                                    "richardson_log_spd",
                                );
                            }
                            ui.selectable_value(
                                &mut self.conv_extrapolate,
                                "richardson_linear".into(),
                                "richardson_linear",
                            );
                        });
                });
                ui.horizontal(|ui| {
                    ui.label("quantities");
                    ui.add(
                        egui::TextEdit::singleline(&mut self.conv_quantities)
                            .hint_text("optional comma filter, e.g. C*, eigenvalue*"),
                    );
                });
                self.conv_factor = self.conv_factor.clamp(0.1, 0.95);
                if self.convergence_running() {
                    ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(if self.conv_grids >= 3 {
                        "3-grid GCI solves are running (the toolbar shows the stage; Cancel stops it)..."
                    } else {
                        "two solves are running (the toolbar shows the stage; Cancel stops it)..."
                    });
                });
                }
                if let Some(c) = &self.convergence {
                    let ok = c["converged"] == true;
                    let cells_desc = if c["cells"].get("medium").and_then(Value::as_u64).is_some() {
                        format!(
                            "{} -> {} -> {} cells",
                            c["cells"]["coarse"], c["cells"]["medium"], c["cells"]["refined"]
                        )
                    } else {
                        format!(
                            "{} to {} cells",
                            c["cells"]["coarse"], c["cells"]["refined"]
                        )
                    };
                    let detail = format!(
                        "{cells_desc} · {:.1} s",
                        c["seconds"].as_f64().unwrap_or(0.0)
                    );
                    convergence_summary_card(
                        ui,
                        ok,
                        c["worst_relative"].as_f64().unwrap_or(f64::NAN),
                        &detail,
                    );
                    if let Some(gci) = c.get("gci").filter(|v| v.is_object()) {
                        let obs = gci["observed_order"]
                            .as_f64()
                            .map_or("--".into(), |p| format!("{p:.2}"));
                        let g21 = gci["gci_21"].as_f64().unwrap_or(f64::NAN);
                        let reff = gci["r_eff"].as_f64().unwrap_or(f64::NAN);
                        let reg = gci["regime"].as_str().unwrap_or("--");
                        ui.weak(format!(
                            "GCI: regime={reg}, r_eff={reff:.2}, p_obs={obs}, GCI_21={g21:.2e}"
                        ));
                    }
                    for w in c["warnings"].as_array().into_iter().flatten() {
                        let code = w["code"].as_str().unwrap_or("warning");
                        let msg = w["message"].as_str().unwrap_or("");
                        ui.colored_label(theme::activity_text(ui.ctx()), format!("[{code}] {msg}"));
                    }
                    let has_med = c["grids"].as_u64().unwrap_or(2) >= 3;
                    egui::Grid::new("conv_rows")
                        .num_columns(if has_med { 6 } else { 4 })
                        .striped(true)
                        .show(ui, |ui| {
                            for r in c["rows"].as_array().into_iter().flatten().take(40) {
                                ui.label(r["quantity"].as_str().unwrap_or(""));
                                ui.monospace(format!(
                                    "{:.6e}",
                                    r["coarse"].as_f64().unwrap_or(f64::NAN)
                                ));
                                if has_med {
                                    ui.monospace(format!(
                                        "{:.6e}",
                                        r["medium"].as_f64().unwrap_or(f64::NAN)
                                    ));
                                }
                                ui.monospace(format!(
                                    "{:.6e}",
                                    r["refined"].as_f64().unwrap_or(f64::NAN)
                                ));
                                let pass = r["converged"] == true;
                                ui.colored_label(
                                    if pass {
                                        theme::success(ui.ctx())
                                    } else {
                                        theme::activity_text(ui.ctx())
                                    },
                                    format!("{:.1e}", r["relative"].as_f64().unwrap_or(f64::NAN)),
                                );
                                if has_med {
                                    ui.monospace(format!(
                                        "{:.1e}",
                                        r["gci_21"].as_f64().unwrap_or(f64::NAN)
                                    ));
                                }
                                ui.end_row();
                            }
                        });
                } else if let Some(check) = v_info.check {
                    convergence_summary_card(
                        ui,
                        check.passed,
                        check.worst_relative,
                        &check.observable(),
                    );
                    if let (Some(reff), Some(g21)) = (check.r_eff, check.gci_21) {
                        let obs = check
                            .observed_order
                            .map_or("--".into(), |p| format!("{p:.2}"));
                        let reg = check.gci_regime.as_deref().unwrap_or("--");
                        ui.weak(format!(
                            "GCI: regime={reg}, r_eff={reff:.2}, p_obs={obs}, GCI_21={g21:.2e}"
                        ));
                    }
                } else if let crate::shell::Page::Workflow(ref wid) = self.shell.page {
                    if let Some(rec) = self.shell.open.get(wid).and_then(|w| {
                        w.runs.iter().rev().find(|r| {
                            r.status == nyx_engine::facade::store::runs::RunStatus::Ok
                                && r.convergence.is_some()
                                && (r.physics.as_deref() == Some(active.as_str())
                                    || r.physics.is_none())
                        })
                    }) {
                        if let Some(ref c) = rec.convergence {
                            let detail = format!("Recorded on {} · {}", rec.id, c.observable);
                            convergence_summary_card(ui, c.passed, c.worst_relative, &detail);
                        }
                    }
                }
                self.validated_line(ui);
            },
        );
        if start {
            self.check_convergence();
        }
        if spec != spec0 {
            self.set_problem(&active, &spec);
        }
        // in the window of the shell Compute is the one filled button of the bar (ADR 124)
        if self.shell.active() {
            return;
        }
        ui.add_space(8.0);
        let ok = self.can_queue_compute() && self.doc.mesh.is_some();
        if ui
            .add_enabled(
                ok,
                egui::Button::new(
                    RichText::new("  Compute  ")
                        .strong()
                        .color(theme::on_accent(ui.ctx())),
                )
                .fill(theme::accent(ui.ctx())),
            )
            .clicked()
        {
            self.compute();
        }
    }

    // ------------------------------------------------------------------ results

    fn tab_results(&mut self, ui: &mut Ui) {
        let units = self.display_units();
        let Some(mut cur) = self.current else {
            let mut action: Option<(String, String, String, bool)> = None;
            if let crate::shell::Page::Workflow(wid) = self.shell.page.clone() {
                if let Some(w) = self.shell.open.get(&wid) {
                    let run = w
                        .focus
                        .as_ref()
                        .and_then(|fid| w.runs.iter().find(|r| &r.id == fid))
                        .or_else(|| {
                            w.runs.iter().rev().find(|r| {
                                r.status == nyx_engine::facade::store::runs::RunStatus::Ok
                            })
                        })
                        .or_else(|| w.runs.last())
                        .cloned();
                    if let Some(r) = run {
                        self.tab_heading(ui, "Results");
                        let tag = match (&r.physics, &r.study) {
                            (Some(p), Some(s)) => format!(" · {}", fmt::human_study_name(p, s)),
                            (Some(p), None) => format!(" · {p}"),
                            _ => String::new(),
                        };
                        ui.label(RichText::new(format!("Run {}{tag}", r.id)).strong());
                        ui.weak(format!("{} · {:.2} s · {:?}", r.t, r.sec, r.status));
                        if !r.metrics.is_empty() {
                            ui.add_space(6.0);
                            egui::Grid::new("recorded_run_metrics")
                                .num_columns(2)
                                .spacing([14.0, 4.0])
                                .striped(true)
                                .show(ui, |ui| {
                                    for (k, v) in &r.metrics {
                                        ui.label(fmt::key_label(k));
                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                ui.monospace(fmt::metric_value_with(k, *v, units));
                                            },
                                        );
                                        ui.end_row();
                                    }
                                });
                        }
                        if let Some(ref c) = r.convergence {
                            ui.add_space(4.0);
                            convergence_summary_card(ui, c.passed, c.worst_relative, &c.observable);
                        }
                        let has_h5 = w.dir.as_ref().is_some_and(|d| {
                            let exp_dir = d.root.join(&w.exp);
                            d.blob_h5(&r.id).exists()
                                || r.artifacts.iter().any(|a| {
                                    (a.kind == "result" || a.path.ends_with(".h5"))
                                        && (d.root.join(&a.path).exists()
                                            || exp_dir.join(&a.path).exists())
                                })
                        });
                        ui.add_space(8.0);
                        if has_h5 {
                            if kit::primary(ui, "Load stored fields").clicked() {
                                action = Some((wid.clone(), w.exp.clone(), r.id.clone(), true));
                            }
                        } else {
                            ui.weak("Recorded scalars only — no HDF5 fields saved for this run; press Compute to generate fields.");
                        }
                        if kit::ghost(ui, "View all runs").clicked() {
                            action = Some((wid.clone(), w.exp.clone(), r.id.clone(), false));
                        }
                        if let Some((wid, exp, rid, load_h5)) = action {
                            if load_h5 {
                                self.load_run_results(&wid, &exp, &rid);
                            } else if let Some(w) = self.shell.open.get_mut(&wid) {
                                w.sub = crate::shell::Sub::Runs;
                            }
                        }
                        return;
                    }
                }
            }
            ui.weak("No results yet. Press Compute.");
            return;
        };
        self.tab_heading(ui, "Results");
        crate::spans::span("preview_banner", || self.preview_banner(ui));
        crate::spans::span("stale_band", || self.stale_band(ui));
        crate::spans::span("validated_line", || self.validated_line(ui));
        if self.results.len() > 1 {
            let stale: Vec<bool> = (0..self.results.len())
                .map(|i| self.stale_reason(i).is_some())
                .collect();
            let label = |i: usize, rv: &ResultView| {
                let title = rv
                    .physics
                    .as_deref()
                    .map(|p| fmt::human_study_name(p, &rv.result.study))
                    .unwrap_or_else(|| rv.name.clone());
                if stale[i] {
                    format!("{title} (stale)")
                } else {
                    title
                }
            };
            egui::ComboBox::from_id_salt("result_sel")
                .selected_text(label(cur, &self.results[cur]))
                .show_ui(ui, |ui| {
                    for (i, r) in self.results.iter().enumerate() {
                        ui.selectable_value(&mut cur, i, label(i, r));
                    }
                });
            if cur != self.current.unwrap() {
                self.current = Some(cur);
                self.show_results = true;
            }
        } else {
            let rv = &self.results[cur];
            let title = rv
                .physics
                .as_deref()
                .map(|p| fmt::human_study_name(p, &rv.result.study))
                .unwrap_or_else(|| rv.name.clone());
            ui.label(RichText::new(title).strong());
        }
        let cmap = self.colormap;
        let mut fit = false;
        let mut zoom_bbox: Option<([f32; 3], [f32; 3])> = None;
        type SyncVpClip = Option<(Option<u8>, f32, bool, f32, Option<Arc<Vec<f32>>>)>;
        let mut sync_vp_clip: SyncVpClip = None;
        let mut sync_vp_deform: Option<(bool, Option<f32>, bool, BoundaryDisplayMode)> = None;
        let mesh_n_points = self.doc.mesh.as_ref().map(|m| m.n_points()).unwrap_or(0);
        let mut show_edges_local = self.show_edges;
        let display_title = self.results[cur]
            .physics
            .as_deref()
            .map(|p| fmt::human_study_name(p, &self.results[cur].result.study))
            .unwrap_or_else(|| self.results[cur].name.clone());

        let mut open_field_cmap_picker = false;
        let field_cmap_on = matches!(
            self.active_picker().open,
            Some(crate::picker::PickerKind::FieldAndColormap)
        );
        ui.add_space(6.0);
        kit::shaded_section(
            ui,
            theme::SectionTone::Materials,
            "Field & Display",
            Some(&display_title),
            |ui| {
                let rv = &mut self.results[cur];
                rv.sync_sol_warp();
                let nsol = rv.sols.len();
                let has_harmonic = rv.supports_harmonic_phase();
                if nsol > 1 {
                    ui.horizontal(|ui| {
                        let play_lbl = if has_harmonic {
                            if rv.playing {
                                "⏹ Stop"
                            } else {
                                "Cycle modes"
                            }
                        } else if rv.playing {
                            "⏸ Pause"
                        } else {
                            "▶ Play"
                        };
                        let play_hint = if has_harmonic {
                            "Step sequentially through the solved modes"
                        } else {
                            "Play or pause solution sequence"
                        };
                        if ui.small_button(play_lbl).on_hover_text(play_hint).clicked() {
                            rv.playing = !rv.playing;
                            if rv.playing {
                                rv.phase_playing = false;
                                rv.last_phase_step = None;
                                rv.last_step = Some(std::time::Instant::now());
                            }
                        }
                        if ui.small_button("<").clicked() && rv.sol > 0 {
                            rv.playing = false;
                            let target = rv.sol - 1;
                            rv.set_sol(target);
                        }
                        let mut s = rv.sol;
                        ui.spacing_mut().slider_width =
                            (ui.available_width() - 280.0).clamp(50.0, 220.0);
                        let rail = ui.visuals().text_color().gamma_multiply(0.35);
                        ui.visuals_mut().widgets.inactive.bg_fill = rail;
                        if ui
                            .add(egui::Slider::new(&mut s, 0..=nsol - 1).show_value(false))
                            .changed()
                        {
                            rv.playing = false;
                            rv.set_sol(s);
                        }
                        if ui.small_button(">").clicked() && rv.sol + 1 < nsol {
                            rv.playing = false;
                            let target = rv.sol + 1;
                            rv.set_sol(target);
                        }
                        ui.label(rv.sols[rv.sol].label.clone());
                    });
                } else {
                    ui.label(rv.sols[0].label.clone());
                }
                if rv.supports_harmonic_phase() {
                    let mut deg = rv.phase_rad.to_degrees().rem_euclid(360.0);
                    egui::Frame::new()
                        .stroke(egui::Stroke::new(1.0, theme::line(ui.ctx())))
                        .corner_radius(egui::CornerRadius::same(8))
                        .inner_margin(egui::Margin::same(8))
                        .show(ui, |ui| {
                            ui.horizontal(|ui| {
                                ui.label(RichText::new("Harmonic phase φ").small().strong());
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| {
                                        ui.weak(format!("{deg:.0}°"));
                                    },
                                );
                            });
                            ui.horizontal(|ui| {
                                let phase_lbl = if rv.phase_playing {
                                    "⏸ Pause φ"
                                } else {
                                    "▶ Play φ"
                                };
                                if ui.small_button(phase_lbl).clicked() {
                                    rv.phase_playing = !rv.phase_playing;
                                    if rv.phase_playing {
                                        rv.playing = false;
                                        rv.last_phase_step = Some(std::time::Instant::now());
                                    } else {
                                        rv.last_phase_step = None;
                                    }
                                }
                                ui.spacing_mut().slider_width =
                                    (ui.available_width() - 120.0).clamp(60.0, 200.0);
                                if ui
                                    .add(
                                        egui::Slider::new(&mut deg, 0.0..=360.0)
                                            .suffix("°")
                                            .fixed_decimals(0),
                                    )
                                    .changed()
                                {
                                    rv.phase_playing = false;
                                    rv.last_phase_step = None;
                                    rv.phase_rad = deg.to_radians();
                                    rv.values_cache = None;
                                    rv.disp_cache = None;
                                }
                                if ui.small_button("0°").clicked() {
                                    rv.phase_playing = false;
                                    rv.last_phase_step = None;
                                    rv.phase_rad = 0.0;
                                    rv.values_cache = None;
                                    rv.disp_cache = None;
                                }
                            });
                            ui.weak(if rv.has_disp {
                                "Sweeps φ in [0, 360°]: moves deformed shape Re(u·e^{iφ}) and colors"
                            } else {
                                "Sweeps φ in [0, 360°]: animates harmonic field Re(F·e^{iφ})"
                            });
                        });
                }
                let sol = rv.sol.min(nsol - 1);
                let names: Vec<String> = rv.sols[sol]
                    .fields
                    .iter()
                    .map(|f| format!("{} [{}]", f.name, f.unit))
                    .collect();
                if rv.field >= names.len() {
                    rv.field = 0;
                }
                ui.horizontal(|ui| {
                    ui.label("Field");
                    egui::ComboBox::from_id_salt("field_sel")
                        .selected_text(names[rv.field].clone())
                        .show_ui(ui, |ui| {
                            for (i, n) in names.iter().enumerate() {
                                ui.selectable_value(&mut rv.field, i, n);
                            }
                        });
                });
                field_component_strip(ui, rv, false);
                if rv.current_solution_has_split_fields() {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Interface fields");
                        if ui
                            .selectable_label(!rv.smooth_boundaries, "Split by material")
                            .on_hover_text("Average within each material only, preserving jumps at interfaces (matches nyx figure)")
                            .clicked()
                        {
                            rv.smooth_boundaries = false;
                            rv.values_cache = None;
                        }
                        if ui
                            .selectable_label(rv.smooth_boundaries, "Smoothed")
                            .on_hover_text("Average across material boundaries into one continuous nodal field")
                            .clicked()
                        {
                            rv.smooth_boundaries = true;
                            rv.values_cache = None;
                        }
                    });
                }
                ui.horizontal(|ui| {
                    ui.label("Colours");
                    if ui
                        .selectable_label(field_cmap_on, cmap.name())
                        .on_hover_text("Open Field & Colormap catalog with live swatches")
                        .clicked()
                    {
                        open_field_cmap_picker = true;
                    }
                });
                // range
                let auto = rv.manual_range.is_none();
                let mut auto_sel = auto;
                ui.horizontal(|ui| {
                    ui.checkbox(&mut auto_sel, "auto range");
                    if !auto_sel {
                        let (lo, hi) = rv.manual_range.unwrap_or_else(|| {
                            rv.manual_range = None;
                            rv.range()
                        });
                        let (mut a, mut b) = (lo as f64, hi as f64);
                        let c1 = num_id(ui, "manual_range_lo", &mut a).changed();
                        ui.label("to");
                        let c2 = num_id(ui, "manual_range_hi", &mut b).changed();
                        if c1 || c2 || rv.manual_range.is_none() {
                            rv.manual_range = Some((a as f32, b as f32));
                        }
                    }
                });
                if auto_sel {
                    rv.manual_range = None;
                } else if rv.manual_range.is_none() {
                    let r = rv.range();
                    rv.manual_range = Some(r);
                }

                // Deformation amplitude controls with per-mode auto scale & 1× true scale on physical solves (`V2`, `V10`)
                rv.sync_sol_warp();
                let unscaled = rv.is_unscaled_eigenmode();
                let bmode = rv.boundary_display_mode();
                if rv.has_disp {
                    ui.horizontal(|ui| {
                        ui.label("Deformation amplitude");
                        if rv.sols.len() > 1 {
                            ui.weak("per-mode");
                        }
                    });
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().slider_width =
                            (ui.available_width() - 230.0).clamp(60.0, 180.0);
                        let rail = ui.visuals().text_color().gamma_multiply(0.35);
                        ui.visuals_mut().widgets.inactive.bg_fill = rail;
                        let base_max = if rv.auto_warp > 0.0 {
                            rv.auto_warp * 10.0
                        } else {
                            1.0
                        };
                        let max = base_max.max(rv.warp);
                        if ui
                            .add(
                                egui::Slider::new(&mut rv.warp, 0.0..=max)
                                    .logarithmic(false)
                                    .custom_formatter(|v, _| format!("{:.3e}", v)),
                            )
                            .changed()
                        {
                            rv.warp_is_auto = false;
                        }
                        if ui.small_button("auto").clicked() {
                            rv.warp = rv.auto_warp;
                            rv.warp_is_auto = true;
                        }
                        if unscaled {
                            ui.add_enabled(false, egui::Button::new("1× n/a").small())
                                .on_disabled_hover_text(
                                    "Eigenmodes are unscaled; 1× physical scale applies only to static/driven solves",
                                );
                        } else if ui
                            .small_button("1×")
                            .on_hover_text("True 1:1 physical deformation scale")
                            .clicked()
                        {
                            rv.warp = 1.0;
                            rv.warp_is_auto = false;
                        }
                        if ui.small_button("0").clicked() {
                            rv.warp = 0.0;
                            rv.warp_is_auto = false;
                        }
                    });
                    if unscaled {
                        ui.weak("Eigenmodes are unscaled; 1× physical applies only to static/driven solves");
                    }
                    ui.checkbox(&mut rv.show_undeformed, "Show undeformed outline");
                    sync_vp_deform = Some((
                        rv.show_undeformed,
                        (rv.warp != 0.0).then_some(rv.warp),
                        unscaled,
                        bmode,
                    ));
                } else {
                    sync_vp_deform = Some((false, None, unscaled, bmode));
                }

                // 3D visualization controls: Clip plane & surface transparency (L2)
                if rv.result.dim == 3 {
                    ui.add_space(2.0);
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Clip plane");
                        for (ax, lbl) in [
                            (None, "Off"),
                            (Some(0u8), "X"),
                            (Some(1u8), "Y"),
                            (Some(2u8), "Z"),
                        ] {
                            if ui.selectable_label(rv.clip_axis == ax, lbl).clicked() {
                                rv.clip_axis = ax;
                            }
                        }
                    });
                    if rv.clip_axis.is_some() {
                        ui.horizontal(|ui| {
                            ui.label("offset");
                            ui.add(
                                egui::Slider::new(&mut rv.clip_offset, 0.0..=1.0).fixed_decimals(2),
                            );
                            ui.checkbox(&mut rv.clip_invert, "invert");
                        });
                    }
                    ui.horizontal(|ui| {
                        ui.label("surface opacity");
                        ui.add(
                            egui::Slider::new(&mut rv.surface_alpha, 0.1..=1.0).fixed_decimals(2),
                        );
                    });
                    let slice_vals = if rv.clip_axis.is_some() {
                        rv.vertex_slice_values(mesh_n_points)
                    } else {
                        None
                    };
                    sync_vp_clip = Some((
                        rv.clip_axis,
                        rv.clip_offset,
                        rv.clip_invert,
                        rv.surface_alpha,
                        slice_vals,
                    ));
                }

                ui.horizontal(|ui| {
                    ui.checkbox(&mut show_edges_local, "mesh edges");
                    if ui.button("Fit view").clicked() {
                        fit = true;
                    }
                    if ui
                        .button("Zoom to field")
                        .on_hover_text("Focus viewport on the active field region (≥ 5% of peak)")
                        .clicked()
                    {
                        let vals = rv.field_values();
                        let (mut vmin, mut vmax) = (f32::INFINITY, f32::NEG_INFINITY);
                        for &v in vals.iter() {
                            if v.is_finite() {
                                vmin = vmin.min(v);
                                vmax = vmax.max(v);
                            }
                        }
                        let peak = (vmax - vmin).abs().max(1e-30);
                        let thresh = 0.05 * peak;
                        let (mut lo, mut hi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
                        let mut count = 0usize;
                        for (p, &v) in rv.display.points.iter().zip(vals.iter()) {
                            if v.is_finite() && (v - vmin).abs() >= thresh {
                                for k in 0..3 {
                                    lo[k] = lo[k].min(p[k]);
                                    hi[k] = hi[k].max(p[k]);
                                }
                                count += 1;
                            }
                        }
                        if count > 0 {
                            for k in 0..3 {
                                let span = (hi[k] - lo[k]).max(1e-9);
                                let pad = 0.15 * span;
                                lo[k] -= pad;
                                hi[k] += pad;
                            }
                            zoom_bbox = Some((lo, hi));
                        }
                    }
                });
            },
        );
        self.show_edges = show_edges_local;
        if let Some((ax, off, inv, alpha, svals)) = sync_vp_clip {
            self.vp.clip_axis = ax;
            self.vp.clip_offset = off;
            self.vp.clip_invert = inv;
            self.vp.surface_alpha = alpha;
            self.vp.slice_mesh = if ax.is_some() {
                self.doc.mesh.clone()
            } else {
                None
            };
            self.vp.slice_values = svals;
        }
        if let Some((show_und, def_scale, def_unscaled, bmode)) = sync_vp_deform {
            self.vp.show_undeformed = show_und;
            self.vp.deformation_scale = def_scale;
            self.vp.deformation_unscaled = def_unscaled;
            self.vp.boundary_mode = bmode;
        }
        if let Some(bb) = zoom_bbox {
            self.vp.fit_bbox = Some(bb);
            self.vp.fit_token += 1;
        } else if fit {
            self.vp.fit_bbox = None;
            self.vp.fit_token += 1;
        }
        self.colormap = cmap;
        if open_field_cmap_picker {
            self.open_picker(ui.ctx(), crate::picker::PickerKind::FieldAndColormap);
        }
        ui.add_space(8.0);
        let rv = &self.results[cur];
        let dofs_badge = format!("{} DoFs · {:.2} s", rv.result.dofs, rv.result.seconds);
        kit::shaded_section(
            ui,
            theme::SectionTone::Materials,
            "Solved Quantities",
            Some(&dofs_badge),
            |ui| {
                // Transient heat undershoot hint (J4)
                if let Some((later_min, t0_min)) = rv.heat_undershoot() {
                    ui.label(
                RichText::new(format!(
                    "Note: T_min ({later_min:.2} K) dips below initial T ({t0_min:.2} K) — finer time steps (larger n_out) or mesh refinement reduce discrete undershoot."
                ))
                .small()
                .color(theme::activity_text(ui.ctx())),
            );
                }

                // Partition scalars into: mode summaries (L3), polarisation shares (L3), raw JSON metadata (I2), and main summary grid (I2, J2)
                let mut raw_meta: Vec<(&str, &nyx_engine::facade::physics::Scalar)> = Vec::new();
                let mut pol_shares: Vec<(&str, f64)> = Vec::new();
                let mut mode_fre: BTreeMap<usize, f64> = BTreeMap::new();
                let mut mode_q: BTreeMap<usize, f64> = BTreeMap::new();
                let mut mode_f_only: BTreeMap<usize, f64> = BTreeMap::new();
                let mut consumed_mode_keys: BTreeSet<usize> = BTreeSet::new();

                for (idx, (n, v)) in rv.result.scalars.iter().enumerate() {
                    if is_internal_json_scalar(n, v) {
                        raw_meta.push((n.as_str(), v));
                        continue;
                    }
                    let low = n.to_ascii_lowercase();
                    if (low.contains("share") || low.contains("fraction"))
                        && matches!(v, nyx_engine::facade::physics::Scalar::Num(_))
                    {
                        if let nyx_engine::facade::physics::Scalar::Num(x) = v {
                            pol_shares.push((n.as_str(), *x));
                            continue;
                        }
                    }
                    if let Some(rest) = n
                        .strip_prefix("f re ")
                        .and_then(|r| r.strip_suffix(" (Hz)"))
                    {
                        if let Ok(m) = rest.trim().parse::<usize>() {
                            if let nyx_engine::facade::physics::Scalar::Num(x) = v {
                                mode_fre.insert(m, *x);
                                consumed_mode_keys.insert(idx);
                                continue;
                            }
                        }
                    }
                    if let Some(rest) = n
                        .strip_prefix("f im ")
                        .and_then(|r| r.strip_suffix(" (Hz)"))
                    {
                        if rest.trim().parse::<usize>().is_ok() {
                            consumed_mode_keys.insert(idx);
                            continue;
                        }
                    }
                    if let Some(rest) = n.strip_prefix('Q') {
                        if let Ok(m) = rest.trim().parse::<usize>() {
                            if let nyx_engine::facade::physics::Scalar::Num(x) = v {
                                mode_q.insert(m, *x);
                                consumed_mode_keys.insert(idx);
                                continue;
                            }
                        }
                    }
                    if let Some(rest) = n.strip_prefix('f').and_then(|r| r.strip_suffix(" (Hz)")) {
                        if let Ok(m) = rest.trim().parse::<usize>() {
                            if let nyx_engine::facade::physics::Scalar::Num(x) = v {
                                mode_f_only.insert(m, *x);
                            }
                            consumed_mode_keys.insert(idx);
                        }
                    }
                }

                let mut mode_indices: BTreeSet<usize> = mode_fre
                    .keys()
                    .copied()
                    .chain(mode_f_only.keys().copied())
                    .collect();
                if mode_indices.is_empty() && !mode_q.is_empty() {
                    mode_indices.extend(mode_q.keys().copied());
                }

                let mut copy_rows: Vec<(String, String)> = Vec::new();
                egui::Grid::new("scalars")
                    .num_columns(2)
                    .striped(true)
                    .spacing([14.0, 3.0])
                    .show(ui, |ui| {
                        for m in &mode_indices {
                            let f_val = mode_fre.get(m).or_else(|| mode_f_only.get(m)).copied();
                            let q_val = mode_q.get(m).copied();
                            let val_str = match (f_val, q_val) {
                                (Some(f), Some(q)) => {
                                    let f_s = fmt::freq_with(f, units.frequency);
                                    let q_s = if !q.is_finite() || q.abs() > 1e12 {
                                        "∞".to_string()
                                    } else if q.abs() >= 1e5 {
                                        format!("{q:.2e}")
                                    } else {
                                        format!("{q:.0}")
                                    };
                                    format!("f = {f_s} (Q {q_s})")
                                }
                                (Some(f), None) => {
                                    format!("f = {}", fmt::freq_with(f, units.frequency))
                                }
                                (None, Some(q)) => format!("Q = {q:.3e}"),
                                (None, None) => String::new(),
                            };
                            if !val_str.is_empty() {
                                let lbl = format!("Mode {m}");
                                copy_rows.push((lbl.clone(), val_str.clone()));
                                ui.label(&lbl);
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| {
                                        let vr = ui
                                            .add(
                                                egui::Label::new(
                                                    RichText::new(&val_str).monospace(),
                                                )
                                                .sense(egui::Sense::click()),
                                            )
                                            .on_hover_text("Right-click to copy");
                                        vr.context_menu(|ui| {
                                            if ui.button("Copy value").clicked() {
                                                ui.ctx().copy_text(val_str.clone());
                                                ui.close();
                                            }
                                            if ui.button("Copy name = value").clicked() {
                                                ui.ctx().copy_text(format!("{lbl} = {val_str}"));
                                                ui.close();
                                            }
                                        });
                                    },
                                );
                                ui.end_row();
                            }
                        }

                        for (idx, (n, v)) in rv.result.scalars.iter().enumerate() {
                            if consumed_mode_keys.contains(&idx) || is_internal_json_scalar(n, v) {
                                continue;
                            }
                            let low = n.to_ascii_lowercase();
                            if (low.contains("share") || low.contains("fraction"))
                                && matches!(v, nyx_engine::facade::physics::Scalar::Num(_))
                            {
                                continue;
                            }
                            let val_str = match v {
                                nyx_engine::facade::physics::Scalar::Num(x) => {
                                    format_result_scalar(n, *x, units)
                                }
                                nyx_engine::facade::physics::Scalar::Text(t) => t.clone(),
                            };
                            copy_rows.push((n.clone(), val_str.clone()));
                            ui.label(n);
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    let vr = ui
                                        .add(
                                            egui::Label::new(RichText::new(&val_str).monospace())
                                                .sense(egui::Sense::click()),
                                        )
                                        .on_hover_text("Right-click to copy");
                                    let n_clone = n.clone();
                                    vr.context_menu(|ui| {
                                        if ui.button("Copy value").clicked() {
                                            ui.ctx().copy_text(val_str.clone());
                                            ui.close();
                                        }
                                        if ui.button("Copy name = value").clicked() {
                                            ui.ctx().copy_text(format!("{n_clone} = {val_str}"));
                                            ui.close();
                                        }
                                    });
                                },
                            );
                            ui.end_row();
                        }
                    });
                if !copy_rows.is_empty() {
                    ui.add_space(4.0);
                    let stamp_id = ui.make_persistent_id("scalars_copied_at");
                    let copied_recently = ui
                        .ctx()
                        .data(|d| d.get_temp::<std::time::Instant>(stamp_id))
                        .is_some_and(|t| t.elapsed().as_secs_f32() < 1.5);
                    ui.horizontal(|ui| {
                        let copy_lbl = if copied_recently {
                            "Copied"
                        } else {
                            "Copy all scalars"
                        };
                        if kit::ghost(ui, copy_lbl)
                            .on_hover_text("Copy all solved scalars as tab-separated rows")
                            .clicked()
                        {
                            let tsv = copy_rows
                                .iter()
                                .map(|(k, v)| format!("{k}\t{v}"))
                                .collect::<Vec<_>>()
                                .join("\n");
                            ui.ctx().copy_text(tsv);
                            ui.ctx()
                                .data_mut(|d| d.insert_temp(stamp_id, std::time::Instant::now()));
                        }
                    });
                }

                if !pol_shares.is_empty() {
                    egui::CollapsingHeader::new(format!(
                        "Polarisation shares ({})",
                        pol_shares.len()
                    ))
                    .id_salt("pol_shares_group")
                    .default_open(false)
                    .show(ui, |ui| {
                        egui::Grid::new("pol_shares_grid")
                            .num_columns(2)
                            .striped(true)
                            .spacing([14.0, 3.0])
                            .show(ui, |ui| {
                                for (n, x) in &pol_shares {
                                    ui.label(*n);
                                    ui.with_layout(
                                        egui::Layout::right_to_left(egui::Align::Center),
                                        |ui| {
                                            ui.monospace(fmt::share_pct(*x));
                                        },
                                    );
                                    ui.end_row();
                                }
                            });
                    });
                }

                if !raw_meta.is_empty() {
                    egui::CollapsingHeader::new(format!(
                        "Details / raw metadata ({})",
                        raw_meta.len()
                    ))
                    .id_salt("raw_metadata_group")
                    .default_open(false)
                    .show(ui, |ui| {
                        for (n, v) in &raw_meta {
                            ui.label(RichText::new(*n).small().strong());
                            let txt = match v {
                                nyx_engine::facade::physics::Scalar::Num(x) => format!("{x:.6e}"),
                                nyx_engine::facade::physics::Scalar::Text(t) => t.clone(),
                            };
                            ui.add(egui::Label::new(RichText::new(txt).monospace().small()).wrap());
                        }
                    });
                }
            },
        );

        ui.add_space(8.0);
        kit::shaded_section(
            ui,
            theme::SectionTone::Verification,
            "Verification & Diagnostics",
            None,
            |ui| {
                if let Some(diag) = &rv.result.diagnostics {
                    ui.horizontal_wrapped(|ui| {
                        let status_color = if diag.converged {
                            theme::success(ui.ctx())
                        } else {
                            theme::danger(ui.ctx())
                        };
                        ui.colored_label(
                            status_color,
                            if diag.converged {
                                "solver converged"
                            } else {
                                "solver NOT converged"
                            },
                        );
                        ui.weak(format!(
                            "({}) | algebraic res {:.2e}",
                            diag.solver_kind, diag.max_algebraic_residual
                        ));
                    });
                    for w in &diag.warnings {
                        let col = match w.severity {
                            nyx_engine::facade::physics::DiagnosticSeverity::Error => {
                                theme::danger(ui.ctx())
                            }
                            nyx_engine::facade::physics::DiagnosticSeverity::Warning => {
                                theme::activity_text(ui.ctx())
                            }
                            nyx_engine::facade::physics::DiagnosticSeverity::Info => {
                                theme::muted(ui.ctx())
                            }
                        };
                        ui.colored_label(col, format!("[{}] {}", w.code, w.message));
                    }
                }
                if let Some(eb) = &rv.result.error_budget {
                    let comb = eb
                        .combined_num_uncertainty_rel
                        .map_or("--".into(), |v| format!("{v:.2e}"));
                    let mut line = format!(
                        "Error budget: combined {comb}, algebraic {:.2e}",
                        eb.algebraic_rel
                    );
                    if let Some(sp) = &eb.spatial_discretization {
                        let kind = if sp.is_epistemic_bound {
                            "bound"
                        } else {
                            "est"
                        };
                        line.push_str(&format!(
                            ", spatial {} {:.2e} ({kind})",
                            sp.method, sp.rel_bound
                        ));
                        if sp.extrapolated_scalars_only == Some(true) {
                            line.push_str(" [extrapolated scalars only]");
                        }
                    }
                    if let Some(t) = eb.temporal_rel {
                        line.push_str(&format!(", temporal {t:.2e}"));
                    }
                    if let Some(m) = eb.model_truncation_rel {
                        line.push_str(&format!(", truncation {m:.2e}"));
                    }
                    ui.weak(line);
                }
                crate::spans::span("solver_log", || {
                    // closed until opened: drawing eleven short monospace lines for the first time cost 14 ms in the frame after a result arrives (P3
                    // frame log; neither one label for the whole log nor laying the glyphs out beforehand made it cheaper), and the header says how many
                    egui::CollapsingHeader::new(format!(
                        "What the solver did ({} lines)",
                        rv.result.log.len()
                    ))
                    .default_open(false)
                    .show(ui, |ui| {
                        egui::ScrollArea::vertical()
                            .max_height(260.0)
                            .id_salt("solver_log")
                            .show(ui, |ui| {
                                for l in &rv.result.log {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(l).monospace().weak().size(11.0),
                                        )
                                        .wrap(),
                                    );
                                }
                            });
                    });
                });
            },
        );
        ui.add_space(6.0);
        crate::spans::span("reductions", || self.reductions(ui, cur));
        ui.add_space(6.0);
        if ui.button("Export CSV...").clicked() {
            self.export_csv();
        }
    }

    /// What the Reduce form offers for the result on show: its physics, the solution on show, the fields it can read and the regions of its mesh.
    fn reduce_choices(&self, cur: usize) -> Option<(String, usize, Vec<String>, Vec<String>)> {
        if self.results[cur].is_preview() {
            return None;
        }
        let physics = self.results[cur].physics.clone()?;
        let r = &self.results[cur];
        let sol = r.sol.min(r.result.solutions.len().checked_sub(1)?);
        let s = &r.result.solutions[sol];
        let mut names: Vec<String> = s.cell_fields.iter().map(|f| f.name.clone()).collect();
        for f in &s.fields {
            if f.components.is_empty() && !names.contains(&f.name) {
                names.push(f.name.clone());
            }
        }
        if names.is_empty() {
            return None;
        }
        let regions = self.engine.result_regions(&physics);
        Some((physics, sol, names, regions))
    }

    /// The Reduce form: integrals, extremes and the fraction in a region of the field on show, by the engine commands `integrate`, `extremum` and
    /// `confinement` (ADR 90), so the number is the one a script or the MCP server gets. The answers stay listed, newest first.
    fn reductions(&mut self, ui: &mut Ui, cur: usize) {
        let Some((_, _, names, regions)) = self.reduce_choices(cur) else {
            return;
        };
        let f = &mut self.reduce;
        f.field = f.field.min(names.len() - 1);
        f.region = f.region.min(regions.len());
        let mut action: Option<&'static str> = None;
        egui::CollapsingHeader::new("Reduce: integral, extremes, fraction").default_open(false).show(ui, |ui| {
            ui.weak("Computed by the engine on the cells the result was solved on: the same numbers a script, Python client, or MCP server gets.");
            ui.horizontal(|ui| {
                ui.label("Field");
                egui::ComboBox::from_id_salt("reduce_field").selected_text(names[f.field].clone()).show_ui(ui, |ui| {
                    for (i, n) in names.iter().enumerate() {
                        ui.selectable_value(&mut f.field, i, n);
                    }
                });
                egui::ComboBox::from_id_salt("reduce_quantity").selected_text(QUANTITIES[f.quantity.min(2)]).show_ui(ui, |ui| {
                    for (i, n) in QUANTITIES.iter().enumerate() {
                        ui.selectable_value(&mut f.quantity, i, *n);
                    }
                });
            });
            ui.horizontal(|ui| {
                ui.label("Region");
                egui::ComboBox::from_id_salt("reduce_region").selected_text(if f.region == 0 { "whole mesh".to_string() } else { regions[f.region - 1].clone() }).show_ui(ui, |ui| {
                    ui.selectable_value(&mut f.region, 0, "whole mesh");
                    for (i, r) in regions.iter().enumerate() {
                        ui.selectable_value(&mut f.region, i + 1, r);
                    }
                });
            });
            ui.horizontal(|ui| {
                ui.label("Formula");
                ui.add(egui::TextEdit::singleline(&mut f.formula).desired_width(ui.available_width().min(320.0)).hint_text("e.g. eps_r * norm2(E), or where(z > 0, abs2(Ex), 0)"))
                    .on_hover_text("When this is not empty, Integral, Largest and Smallest read the formula instead of the field and quantity above. Names: the fields of the result, x y z, material values (eps_r, rho), region(\"Si\"), where(c, a, b), vectors (E: dot, cross, norm, norm2). The same language as the `expr` of a script or the MCP server.");
            });
            ui.horizontal(|ui| {
                if ui.button("Integral").on_hover_text("the integral over the region (a complex field with the value quantity gives re + im i); of the formula when there is one").clicked() {
                    action = Some("integrate");
                }
                if ui.button("Largest").on_hover_text("the largest real value at the nodes of the region").clicked() {
                    action = Some("max");
                }
                if ui.button("Smallest").clicked() {
                    action = Some("min");
                }
                if ui.add_enabled(f.region > 0, egui::Button::new("Fraction in region")).on_hover_text("the integral of the squared moduli of the components of the vector this field belongs to (Ex, Ey, Ez for Ex) over the region, divided by the same over the whole mesh; no material weight").clicked() {
                    action = Some("fraction");
                }
            });
            for l in f.lines.iter().take(8) {
                ui.add(egui::Label::new(RichText::new(l).monospace().size(11.0)).wrap());
            }
        });
        if let Some(a) = action {
            self.reduce_now(a);
        }
    }

    /// Runs one reduction of the Reduce form (`integrate`, `max`, `min` or `fraction`) on the field, quantity and region it holds, through the engine
    /// command of that name, and puts the answer first in its list.
    pub fn reduce_now(&mut self, action: &str) {
        let Some(cur) = self.current else { return };
        let Some((physics, sol, names, regions)) = self.reduce_choices(cur) else {
            return;
        };
        let name = names[self.reduce.field.min(names.len() - 1)].clone();
        let quantity = self.reduce.quantity.min(2);
        let region = (self.reduce.region > 0 && self.reduce.region <= regions.len())
            .then(|| regions[self.reduce.region - 1].clone());
        let formula = self.reduce.formula.trim().to_string();
        let expr = if !formula.is_empty() {
            json!(formula)
        } else {
            match quantity {
                1 => json!({ "op": "abs", "args": [name] }),
                2 => json!({ "op": "abs2", "args": [name] }),
                _ => json!(name),
            }
        };
        let label = if !formula.is_empty() {
            format!("`{formula}`")
        } else {
            match quantity {
                1 => format!("|{name}|"),
                2 => format!("|{name}|²"),
                _ => name.clone(),
            }
        };
        let place = region.clone().unwrap_or_else(|| "the whole mesh".into());
        let mut args = json!({ "physics": physics, "solution": sol });
        if let Some(r) = &region {
            args["region"] = json!(r);
        }
        let stale = |v: &Value| {
            if v["stale"] == json!(true) {
                "  (stale result)"
            } else {
                ""
            }
        };
        let line = match action {
            "integrate" => {
                args["expr"] = expr;
                self.cmd("integrate", args).map(|v| {
                    format!(
                        "integral of {label} over {place} = {}{}",
                        reduce_number(&v["value"]),
                        stale(&v)
                    )
                })
            }
            "fraction" => {
                if region.is_none() {
                    self.set_error("fraction: choose a region".to_string());
                    return;
                }
                // the components of the vector this field belongs to: the engine knows them (`field` on the name without its axis letter)
                let stem = name
                    .strip_suffix(['x', 'y', 'z'])
                    .unwrap_or(&name)
                    .to_string();
                let comps: Vec<String> = self
                    .engine
                    .call(
                        "field",
                        &json!({ "physics": physics, "solution": sol, "name": stem }),
                    )
                    .ok()
                    .and_then(|v| {
                        v["components"].as_object().map(|m| {
                            m.values()
                                .filter_map(|c| c["name"].as_str().map(String::from))
                                .collect()
                        })
                    })
                    .unwrap_or_else(|| vec![name.clone()]);
                args["fields"] = json!(comps);
                let shown = comps.join(", ");
                self.cmd("confinement", args).map(|v| {
                    format!(
                        "share of |{shown}|² in {place} = {:.6}{}",
                        v["fraction"].as_f64().unwrap_or(f64::NAN),
                        stale(&v)
                    )
                })
            }
            op => {
                args["expr"] = expr;
                args["op"] = json!(op);
                self.cmd("extremum", args).map(|v| {
                    let at: Vec<String> = v["point"]
                        .as_array()
                        .map(|p| {
                            p.iter()
                                .map(|x| format!("{:.4e}", x.as_f64().unwrap_or(f64::NAN)))
                                .collect()
                        })
                        .unwrap_or_default();
                    format!(
                        "{op} of {label} in {place} = {:.6e} at ({})",
                        v["value"].as_f64().unwrap_or(f64::NAN),
                        at.join(", ")
                    )
                })
            }
        };
        if let Some(l) = line {
            self.reduce.lines.insert(0, l);
            self.reduce.lines.truncate(20);
        }
    }

    // ------------------------------------------------------------------ analysis

    /// Whether the result on show carries a polarization analysis.
    pub fn has_analysis(&self) -> bool {
        self.current
            .is_some_and(|i| self.results[i].analysis.is_some())
    }

    /// The analysis section: Stokes parameters of every optical mode, the Poincare sphere and the table of `nyx-analysis`.
    fn tab_analysis(&mut self, ui: &mut Ui) {
        use nyx_engine::analysis::polarization::{
            mode_markers, sphere_drawing, SphereState, MODE_COLOURS,
        };
        let Some(cur) = self.current else {
            ui.weak("No results yet. Press Compute.");
            return;
        };
        ui.heading("Analysis");
        let mut export: Option<&'static str> = None;
        let mut pick: Option<usize> = None;
        {
            let rv = &mut self.results[cur];
            let selectable = rv.physics.as_deref() == Some("ems");
            let Some(a) = rv.analysis.as_ref() else {
                ui.weak("This result has no polarization analysis. Mode studies of the electromagnetic waves physics have one.");
                return;
            };
            ui.label(RichText::new("Polarization of the modes").strong());
            ui.weak("Stokes parameters from the complex field of each mode, summed over the cross-section. s1 > 0 is x (lateral, quasi-TE), s1 < 0 is z (normal, quasi-TM), s2 the diagonals, s3 the sense of rotation (+ counter-clockwise). P is the degree of polarization: below 1 where the polarization changes across the mode.");
            // the picture
            let side = ui.available_width().clamp(220.0, 360.0);
            let (resp, painter) = ui.allocate_painter(egui::vec2(side, side), egui::Sense::hover());
            let dark = ui.visuals().dark_mode;
            let ink = theme::sphere_ink(dark);
            let with_alpha = |c: Color32, o: f64| {
                Color32::from_rgba_unmultiplied(
                    c.r(),
                    c.g(),
                    c.b(),
                    (o.clamp(0.0, 1.0) * 255.0) as u8,
                )
            };
            let hex = |s: &str| {
                let v = u32::from_str_radix(s.trim_start_matches('#'), 16).unwrap_or(0);
                Color32::from_rgb((v >> 16) as u8, (v >> 8) as u8, v as u8)
            };
            let d = sphere_drawing(side as f64);
            let origin = resp.rect.min;
            let pt = |x: f64, y: f64| origin + egui::vec2(x as f32, y as f32);
            let centre = pt(d.centre.0, d.centre.1);
            let states: Vec<(usize, SphereState)> = a
                .rows
                .iter()
                .enumerate()
                .filter_map(|(i, r)| {
                    r.report.as_ref().map(|m| {
                        (
                            i,
                            SphereState {
                                label: (i + 1).to_string(),
                                s: m.sphere,
                                dashed: r.group.is_some(),
                            },
                        )
                    })
                })
                .collect();
            let markers = mode_markers(
                &states.iter().map(|(_, s)| s.clone()).collect::<Vec<_>>(),
                side as f64,
            );
            let selected = if selectable { Some(rv.sol) } else { None };
            let draw_markers = |front: bool| {
                for (m, (row, _)) in markers.iter().zip(&states) {
                    if m.front != front {
                        continue;
                    }
                    let col =
                        with_alpha(hex(MODE_COLOURS[m.colour]), if front { 1.0 } else { 0.6 });
                    let (tip, c0) = (pt(m.tip.0, m.tip.1), pt(m.centre.0, m.centre.1));
                    if (tip - c0).length() >= 1.0 {
                        let stroke = egui::Stroke::new(1.8, col);
                        if m.dashed {
                            painter.extend(egui::Shape::dashed_line(&[c0, tip], stroke, 4.0, 3.0));
                        } else {
                            painter.line_segment([c0, tip], stroke);
                        }
                    }
                    let big = selected == Some(*row);
                    painter.circle(
                        tip,
                        side * if big { 0.040 } else { 0.030 },
                        col,
                        egui::Stroke::new(if big { 2.0 } else { 0.8 }, theme::on_marker()),
                    );
                    painter.text(
                        tip,
                        egui::Align2::CENTER_CENTER,
                        &m.label,
                        egui::FontId::proportional(side * 0.036),
                        theme::on_marker(),
                    );
                }
            };
            let line = |l: &nyx_engine::analysis::polarization::WireLine| -> Vec<egui::Shape> {
                let pts: Vec<egui::Pos2> = l.pts.iter().map(|p| pt(p.0, p.1)).collect();
                if l.front {
                    vec![egui::Shape::line(
                        pts,
                        egui::Stroke::new(l.width as f32, with_alpha(ink, l.opacity)),
                    )]
                } else {
                    egui::Shape::dashed_line(
                        &pts,
                        egui::Stroke::new(l.width as f32, with_alpha(ink, l.opacity * 0.6)),
                        2.0,
                        3.0,
                    )
                }
            };
            // far side, the translucent ball, near side, labels
            for l in d.lines.iter().filter(|l| !l.front) {
                painter.extend(line(l));
            }
            draw_markers(false);
            painter.circle(
                centre,
                d.radius as f32,
                with_alpha(theme::sphere_body(), if dark { 0.10 } else { 0.22 }),
                egui::Stroke::new(1.0, with_alpha(ink, 0.6)),
            );
            for l in d.lines.iter().filter(|l| l.front) {
                painter.extend(line(l));
            }
            draw_markers(true);
            for lab in &d.labels {
                painter.text(
                    pt(lab.x, lab.y),
                    egui::Align2::CENTER_CENTER,
                    &lab.text,
                    egui::FontId::proportional(side * 0.05),
                    with_alpha(ui.visuals().text_color(), if lab.front { 0.9 } else { 0.5 }),
                );
            }
            // the modes
            ui.add_space(4.0);
            for (i, r) in a.rows.iter().enumerate() {
                let colour = states
                    .iter()
                    .position(|(k, _)| *k == i)
                    .map(|p| hex(MODE_COLOURS[p % MODE_COLOURS.len()]))
                    .unwrap_or_else(|| ui.visuals().weak_text_color());
                let text = match &r.report {
                    Some(m) => format!(
                        "{:>2}  {} {:.5}  {}  P {:.2}  TE {:.2}{}",
                        i + 1,
                        a.value_label,
                        r.neff.0,
                        m.class.label(),
                        m.dop,
                        m.te_fraction,
                        r.group.map_or(String::new(), |g| format!("  G{}", g + 1))
                    ),
                    None => format!(
                        "{:>2}  {} {:.5}  no intensity",
                        i + 1,
                        a.value_label,
                        r.neff.0
                    ),
                };
                ui.horizontal(|ui| {
                    ui.label(RichText::new("\u{25cf}").color(colour));
                    let on = selected == Some(i);
                    let resp = ui.selectable_label(on, RichText::new(text).monospace().size(11.5));
                    if selectable && resp.clicked() {
                        pick = Some(i);
                    }
                });
            }
            for (gi, g) in a.groups.iter().enumerate() {
                let names: Vec<String> = g.members.iter().map(|i| (i + 1).to_string()).collect();
                egui::CollapsingHeader::new(format!("G{}: modes {} are degenerate", gi + 1, names.join(", "))).default_open(true).show(ui, |ui| {
                    ui.weak("The eigensolver returns some mixture of degenerate modes, so their own points on the sphere are not unique. The group state and the resolved pair are.");
                    if let Some(m) = &g.invariant {
                        ui.label(RichText::new(format!("group: {}", m.summary_line())).monospace().size(11.0));
                    }
                    if let Some(r) = &g.resolved {
                        for (k, rep) in r.reports.iter().enumerate() {
                            if let Some(m) = rep {
                                ui.label(RichText::new(format!("resolved {}: {}", k + 1, m.summary_line())).monospace().size(11.0));
                            }
                        }
                    }
                    if let Some(n) = &g.note {
                        ui.weak(n.clone());
                    }
                });
            }
            egui::CollapsingHeader::new("Table")
                .default_open(false)
                .show(ui, |ui| {
                    egui::ScrollArea::horizontal()
                        .id_salt("pol_table")
                        .show(ui, |ui| {
                            ui.add(
                                egui::Label::new(RichText::new(a.table()).monospace().size(10.5))
                                    .extend(),
                            );
                        });
                });
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                if ui.button("Export CSV...").clicked() {
                    export = Some("csv");
                }
                if ui.button("Export sphere (SVG)...").clicked() {
                    export = Some("svg");
                }
                if ui.button("Copy table").clicked() {
                    ui.ctx().copy_text(a.table());
                }
            });
        }
        if let Some(i) = pick {
            let rv = &mut self.results[cur];
            if i < rv.sols.len() {
                rv.set_sol(i);
            }
        }
        if let Some(kind) = export {
            self.export_analysis(kind);
        }
    }

    /// Bottom panel: interactive component strip, `Study::Driven` S-parameters, and mode/time trend plots.
    pub fn results_panel(&mut self, ui: &mut Ui) {
        let Some(cur) = self.current else { return };
        self.preview_banner(ui);
        self.stale_band(ui);
        field_component_strip(ui, &mut self.results[cur], true);
        if nyx_engine::facade::physics::cqed::DrivenPortData::of(&self.results[cur].result)
            .is_some()
        {
            driven_sparam_plot(ui, &mut self.results[cur]);
            return;
        }
        let rv = &self.results[cur];
        let nsol = rv.sols.len();
        let plot_title = rv
            .physics
            .as_deref()
            .map(|p| fmt::human_study_name(p, &rv.result.study))
            .unwrap_or_else(|| rv.name.clone());
        ui.horizontal(|ui| {
            ui.label(RichText::new(plot_title).strong());
            ui.weak(if nsol > 1 {
                format!("{nsol} solutions · click the plot to show one")
            } else {
                "1 solution".to_string()
            });
        });
        if nsol < 2 {
            ui.weak("Single solution: use the viewport probe (hover) for values.");
            return;
        }
        let fname = rv.sols[rv.sol.min(nsol - 1)]
            .fields
            .get(rv.field)
            .map(|f| f.name.clone())
            .unwrap_or_default();
        let xs: Vec<f64> = rv
            .sols
            .iter()
            .enumerate()
            .map(|(i, s)| s.value.unwrap_or(i as f64 + 1.0))
            .collect();
        let is_modes = rv.sols[0].neff.is_some();
        // eigenfrequencies: solids and the 3D electromagnetic eigenmodes (frequency, no effective index)
        let is_eigen_plot = (rv.physics.as_deref() == Some("sms")
            || (rv.physics.as_deref() == Some("ems") && rv.sols[0].neff.is_none()))
            && rv.sols[0].value.is_some();
        let is_time_plot = !is_eigen_plot && !is_modes && rv.sols[0].value.is_some();
        let t_top = if is_time_plot {
            xs.iter().fold(0.0f64, |m, x| m.max(x.abs()))
        } else {
            1.0
        };
        let (tscale, tunit) = if t_top > 0.0 && t_top < 1e-6 {
            (1e-9, "ns")
        } else if t_top > 0.0 && t_top < 1e-3 {
            (1e-6, "µs")
        } else if t_top > 0.0 && t_top < 1.0 {
            (1e-3, "ms")
        } else {
            (1.0, "s")
        };
        let xlabel = if is_eigen_plot || is_modes {
            "mode number".to_string()
        } else if is_time_plot {
            format!("time ({tunit})")
        } else {
            "solution".to_string()
        };
        let mut max_pts = vec![];
        let mut min_pts = vec![];
        for (i, s) in rv.sols.iter().enumerate() {
            if let Some(f) = s.fields.iter().find(|f| f.name == fname) {
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                for &v in f.values() {
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
                max_pts.push([xs[i], hi]);
                min_pts.push([xs[i], lo]);
            }
        }
        let current = xs[rv.sol.min(nsol - 1)];
        let is_eigen = is_eigen_plot;
        // where each solution sits on the x axis: the mode number for modes, else its own value
        let at: Vec<f64> = if is_eigen || is_modes {
            (0..nsol).map(|i| i as f64 + 1.0).collect()
        } else {
            xs.clone()
        };
        let chosen = rv.sol.min(nsol - 1);
        let shown_colour = ui.visuals().warn_fg_color;
        // frequencies are drawn in the unit of their size (10 GHz, not 10000000000)
        let top = if is_eigen {
            xs.iter().fold(0.0f64, |m, x| m.max(x.abs()))
        } else {
            0.0
        };
        let (fscale, funit) = if top >= 1e9 {
            (1e9, "GHz")
        } else if top >= 1e6 {
            (1e6, "MHz")
        } else if top >= 1e3 {
            (1e3, "kHz")
        } else {
            (1.0, "Hz")
        };
        let ylabel = if is_eigen {
            format!("frequency ({funit})")
        } else if is_modes {
            "|neff|".to_string()
        } else {
            fname.clone()
        };
        let mut plot = egui_plot::Plot::new("summary_plot")
            .set_margin_fraction(egui::vec2(0.08, 0.3))
            .height(ui.available_height().max(90.0))
            .x_axis_label(xlabel)
            .y_axis_label(ylabel)
            .y_axis_formatter(move |m, _| {
                if is_eigen {
                    format_clean_tick(m.value / fscale)
                } else {
                    format_clean_tick(m.value)
                }
            })
            .legend(egui_plot::Legend::default());
        if is_eigen || is_modes {
            plot = plot
                .x_grid_spacer(integer_mode_marks)
                .x_axis_formatter(format_integer_mode_tick);
        } else if is_time_plot {
            plot = plot.x_axis_formatter(move |m, _| format_clean_tick(m.value / tscale));
        }
        let out = plot.show(ui, |p| {
            if is_eigen {
                p.points(
                    egui_plot::Points::new(
                        "f",
                        egui_plot::PlotPoints::from(
                            xs.iter()
                                .enumerate()
                                .map(|(i, _)| [i as f64 + 1.0, xs[i]])
                                .collect::<Vec<_>>(),
                        ),
                    )
                    .radius(4.0),
                );
                p.points(
                    egui_plot::Points::new(
                        "",
                        egui_plot::PlotPoints::from(vec![[chosen as f64 + 1.0, xs[chosen]]]),
                    )
                    .radius(7.0)
                    .color(shown_colour),
                );
            } else if is_modes {
                // neff per mode
                let pts: Vec<[f64; 2]> = rv
                    .sols
                    .iter()
                    .enumerate()
                    .map(|(i, s)| {
                        [
                            i as f64 + 1.0,
                            s.neff.map(|n| n.0.hypot(n.1)).unwrap_or(0.0),
                        ]
                    })
                    .collect();
                let shown = pts[chosen];
                p.points(
                    egui_plot::Points::new("|neff|", egui_plot::PlotPoints::from(pts)).radius(4.0),
                );
                p.points(
                    egui_plot::Points::new("", egui_plot::PlotPoints::from(vec![shown]))
                        .radius(7.0)
                        .color(shown_colour),
                );
            } else {
                p.line(egui_plot::Line::new(
                    format!("max {fname}"),
                    egui_plot::PlotPoints::from(max_pts.clone()),
                ));
                p.line(egui_plot::Line::new(
                    format!("min {fname}"),
                    egui_plot::PlotPoints::from(min_pts.clone()),
                ));
                p.vline(egui_plot::VLine::new("now", current).color(shown_colour));
            }
        });
        // a click on the plot shows the solution nearest to it (the same as the slider and the arrows)
        if out.response.clicked() {
            if let Some(pos) = out.response.interact_pointer_pos() {
                let x = out.transform.value_from_position(pos).x;
                if let Some(i) = nearest_solution(&at, x) {
                    let rv = &mut self.results[cur];
                    if i != rv.sol {
                        rv.set_sol(i);
                    }
                }
            }
        }
    }
}

/// Compact inline field component + complex phase bar (`|E|`, `Ex`, `Ey`, `Ez`, `Re`/`Im`, phase `φ`).
pub fn field_component_strip(ui: &mut Ui, rv: &mut ResultView, compact: bool) {
    if rv.sols.is_empty() {
        return;
    }
    let sol = rv.sol.min(rv.sols.len() - 1);
    let fields = &rv.sols[sol].fields;
    if fields.is_empty() {
        return;
    }
    let cur_idx = rv.field.min(fields.len() - 1);
    let cur_fam = fields[cur_idx].family.clone();
    let cur_comp = fields[cur_idx].component.clone();
    let cur_part = fields[cur_idx].part;

    let mut comps: Vec<(String, String, String)> = Vec::new();
    for f in fields {
        let lbl = if f.component == "|·|" {
            format!("|{}|", f.family)
        } else if f.component == f.family {
            f.family.clone()
        } else {
            format!("{}{}", f.family, f.component)
        };
        if !comps
            .iter()
            .any(|(fam, comp, _)| fam == &f.family && comp == &f.component)
        {
            comps.push((f.family.clone(), f.component.clone(), lbl));
        }
    }

    let re_idx = fields
        .iter()
        .position(|f| f.family == cur_fam && f.component == cur_comp && f.part == FieldPart::Re);
    let im_idx = fields
        .iter()
        .position(|f| f.family == cur_fam && f.component == cur_comp && f.part == FieldPart::Im);
    let has_re_im = re_idx.is_some() && im_idx.is_some();
    let has_phase = compact && rv.supports_harmonic_phase();

    if comps.len() <= 1 && !has_re_im && !has_phase {
        return;
    }

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0;
        if !compact {
            ui.weak("Components");
        }
        for (fam, comp, lbl) in &comps {
            let selected = cur_fam == *fam && cur_comp == *comp;
            if ui.selectable_label(selected, lbl).clicked() && !selected {
                let target = fields
                    .iter()
                    .position(|f| f.family == *fam && f.component == *comp && f.part == cur_part)
                    .or_else(|| {
                        fields.iter().position(|f| {
                            f.family == *fam && f.component == *comp && f.part == FieldPart::Mag
                        })
                    })
                    .or_else(|| {
                        fields.iter().position(|f| {
                            f.family == *fam && f.component == *comp && f.part == FieldPart::Re
                        })
                    })
                    .or_else(|| {
                        fields
                            .iter()
                            .position(|f| f.family == *fam && f.component == *comp)
                    });
                if let Some(idx) = target {
                    rv.field = idx;
                    rv.values_cache = None;
                }
            }
        }
        if has_re_im {
            ui.separator();
            if let Some(r_i) = re_idx {
                if ui.selectable_label(cur_idx == r_i, "Re").clicked() {
                    rv.field = r_i;
                    rv.values_cache = None;
                }
            }
            if let Some(i_i) = im_idx {
                if ui.selectable_label(cur_idx == i_i, "Im").clicked() {
                    rv.field = i_i;
                    rv.phase_playing = false;
                    rv.last_phase_step = None;
                    rv.phase_rad = 0.0;
                    rv.values_cache = None;
                    rv.disp_cache = None;
                }
            }
        }
        if has_phase {
            ui.separator();
            let phase_btn = if rv.phase_playing { "⏸ φ" } else { "▶ φ" };
            if ui
                .small_button(phase_btn)
                .on_hover_text("Animate harmonic phase φ through 0°–360°")
                .clicked()
            {
                rv.phase_playing = !rv.phase_playing;
                if rv.phase_playing {
                    rv.playing = false;
                    rv.last_phase_step = Some(std::time::Instant::now());
                } else {
                    rv.last_phase_step = None;
                }
            }
            let mut deg = rv.phase_rad.to_degrees().rem_euclid(360.0);
            ui.spacing_mut().slider_width = 80.0;
            if ui
                .add(
                    egui::Slider::new(&mut deg, 0.0..=360.0)
                        .suffix("°")
                        .fixed_decimals(0),
                )
                .changed()
            {
                rv.phase_playing = false;
                rv.last_phase_step = None;
                rv.phase_rad = deg.to_radians();
                rv.values_cache = None;
                rv.disp_cache = None;
            }
            if rv.phase_rad.abs() > 1e-4 && ui.small_button("0°").clicked() {
                rv.phase_playing = false;
                rv.last_phase_step = None;
                rv.phase_rad = 0.0;
                rv.values_cache = None;
                rv.disp_cache = None;
            }
        }
    });
}

fn sparam_freq_unit(max_hz: f64) -> (f64, &'static str) {
    if max_hz >= 1e9 {
        (1e9, "GHz")
    } else if max_hz >= 1e6 {
        (1e6, "MHz")
    } else if max_hz >= 1e3 {
        (1e3, "kHz")
    } else {
        (1.0, "Hz")
    }
}

/// Labelled S-parameter curve `(label, [[freq_scaled, y]])`.
pub type SParamCurve = (String, Vec<[f64; 2]>);

/// Converts complex `DrivenPortData::s_matrix` into plot series `(label, [[f_scaled, y]])` in `|S_ij|` (dB) or phase (deg).
pub fn driven_sparam_curves(
    dp: &nyx_engine::facade::physics::cqed::DrivenPortData,
    pair_filter: Option<(usize, usize)>,
    phase_mode: bool,
) -> (f64, &'static str, Vec<SParamCurve>) {
    let n_freqs = dp.freqs_hz.len().min(dp.s_matrix.len());
    let n_ports = dp.ports.len();
    if n_freqs == 0 || n_ports == 0 {
        return (1.0, "Hz", Vec::new());
    }
    let max_f = dp.freqs_hz[..n_freqs]
        .iter()
        .fold(0.0f64, |m, &f| m.max(f.abs()));
    let (fscale, funit) = sparam_freq_unit(max_f);
    let mut curves = Vec::new();
    for i in 0..n_ports {
        for j in 0..n_ports {
            if pair_filter.is_some_and(|p| p != (i, j)) {
                continue;
            }
            let mut pts = Vec::with_capacity(n_freqs);
            for k in 0..n_freqs {
                let Some(c) = dp.s_matrix[k].get(i).and_then(|r| r.get(j)).copied() else {
                    continue;
                };
                if !dp.freqs_hz[k].is_finite() || !c[0].is_finite() || !c[1].is_finite() {
                    continue;
                }
                let y = if phase_mode {
                    c[1].atan2(c[0]).to_degrees()
                } else {
                    20.0 * c[0].hypot(c[1]).max(1e-15).log10()
                };
                pts.push([dp.freqs_hz[k] / fscale, y]);
            }
            if !pts.is_empty() {
                let lbl = if dp.ports[i] == (i + 1).to_string() {
                    format!("S{}{}", i + 1, j + 1)
                } else {
                    format!("S{}{} ({})", i + 1, j + 1, dp.ports[i])
                };
                curves.push((lbl, pts));
            }
        }
    }
    (fscale, funit, curves)
}

fn driven_sparam_plot(ui: &mut Ui, rv: &mut ResultView) {
    let Some(dp) = nyx_engine::facade::physics::cqed::DrivenPortData::of(&rv.result) else {
        return;
    };
    let n_ports = dp.ports.len();
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new("S-parameters").strong());
        if dp.hdm_solves > 0 {
            ui.weak(format!(
                "{} freqs · {} ports · ROM {}",
                dp.freqs_hz.len(),
                n_ports,
                dp.rom_dim
            ));
        } else {
            ui.weak(format!("{} freqs · {} ports", dp.freqs_hz.len(), n_ports));
        }
        ui.separator();
        ui.selectable_value(&mut rv.sparam_phase, false, "|S_ij| (dB)");
        ui.selectable_value(&mut rv.sparam_phase, true, "Phase (°)");
        if n_ports > 1 && n_ports <= 4 {
            ui.separator();
            ui.selectable_value(&mut rv.sparam_pair, None, "All");
            for i in 0..n_ports {
                for j in 0..n_ports {
                    ui.selectable_value(
                        &mut rv.sparam_pair,
                        Some((i, j)),
                        format!("S{}{}", i + 1, j + 1),
                    );
                }
            }
        }
    });
    let (fscale, funit, curves) = driven_sparam_curves(&dp, rv.sparam_pair, rv.sparam_phase);
    if curves.is_empty() {
        ui.weak("No S-parameter sweep data recorded.");
        return;
    }
    let ylabel = if rv.sparam_phase {
        "phase (deg)"
    } else {
        "|S_ij| (dB)"
    };
    let cur_f = rv.sols.get(rv.sol).and_then(|s| s.value);
    let shown_colour = ui.visuals().warn_fg_color;
    let out = egui_plot::Plot::new("driven_sparam_plot")
        .set_margin_fraction(egui::vec2(0.06, 0.16))
        .height(ui.available_height().max(110.0))
        .x_axis_label(format!("frequency ({funit})"))
        .y_axis_label(ylabel)
        .legend(egui_plot::Legend::default())
        .show(ui, |p| {
            for (lbl, pts) in curves {
                if pts.len() == 1 {
                    p.points(
                        egui_plot::Points::new(lbl, egui_plot::PlotPoints::from(pts)).radius(5.0),
                    );
                } else {
                    p.line(egui_plot::Line::new(lbl, egui_plot::PlotPoints::from(pts)));
                }
            }
            if let Some(f) = cur_f {
                p.vline(egui_plot::VLine::new("active", f / fscale).color(shown_colour));
            }
        });
    if out.response.clicked() && rv.sols.len() > 1 {
        if let Some(pos) = out.response.interact_pointer_pos() {
            let x_hz = out.transform.value_from_position(pos).x * fscale;
            let xs: Vec<f64> = rv
                .sols
                .iter()
                .map(|s| s.value.unwrap_or(f64::NAN))
                .collect();
            if let Some(idx) = nearest_solution(&xs, x_hz) {
                if idx != rv.sol {
                    rv.set_sol(idx);
                }
            }
        }
    }
}

/// The index of the solution drawn closest (along x) to `x`; `None` when there is none or `x` is not a number.
pub fn nearest_solution(at: &[f64], x: f64) -> Option<usize> {
    if x.is_nan() {
        return None;
    }
    at.iter()
        .enumerate()
        .filter(|(_, a)| a.is_finite())
        .min_by(|a, b| (a.1 - x).abs().total_cmp(&(b.1 - x).abs()))
        .map(|(i, _)| i)
}

/// Grid ticks for discrete 1-based mode indices: integer values >= 1 with nice integer steps (no fractional `1.1`, `1.2`, ...).
pub fn integer_mode_marks(input: egui_plot::GridInput) -> Vec<egui_plot::GridMark> {
    let (lo, hi) = input.bounds;
    if !lo.is_finite() || !hi.is_finite() || hi < 1.0 {
        return vec![];
    }
    let raw = input.base_step_size.abs().max(1.0);
    let exp = 10f64.powf(raw.log10().floor());
    let norm = raw / exp;
    let nice = if norm <= 1.0 {
        1.0
    } else if norm <= 2.0 {
        2.0
    } else if norm <= 5.0 {
        5.0
    } else {
        10.0
    };
    let step = (nice * exp).round().max(1.0);
    let first = ((lo / step).ceil() * step).max(step);
    let mut marks = Vec::new();
    let mut x = first;
    for _ in 0..512 {
        if x > hi + 1e-9 {
            break;
        }
        if x >= lo - 1e-9 && x >= 1.0 {
            marks.push(egui_plot::GridMark {
                value: x,
                step_size: step,
            });
        }
        x += step;
    }
    marks
}

/// Formats discrete mode-number ticks as integers and hides any non-integer marks.
pub fn format_integer_mode_tick(
    m: egui_plot::GridMark,
    _range: &std::ops::RangeInclusive<f64>,
) -> String {
    let rounded = m.value.round();
    if rounded >= 1.0 && (m.value - rounded).abs() < 1e-6 {
        format!("{rounded:.0}")
    } else {
        String::new()
    }
}

/// What the Reduce form can take of a field.
const QUANTITIES: [&str; 3] = ["value", "modulus", "modulus squared"];

/// A number of a reduction answer as the form shows it: a real one, or `re + im i` for a pair.
pub fn reduce_number(v: &Value) -> String {
    match v {
        Value::Array(a) if a.len() == 2 => format!(
            "{:.6e} + {:.6e} i",
            a[0].as_f64().unwrap_or(f64::NAN),
            a[1].as_f64().unwrap_or(f64::NAN)
        ),
        other => format!("{:.6e}", other.as_f64().unwrap_or(f64::NAN)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_click_on_the_mode_plot_picks_the_nearest_solution() {
        let at = [1.0, 2.0, 3.0, 4.0];
        assert_eq!(nearest_solution(&at, 0.2), Some(0));
        assert_eq!(nearest_solution(&at, 2.4), Some(1));
        assert_eq!(nearest_solution(&at, 2.6), Some(2));
        assert_eq!(nearest_solution(&at, 99.0), Some(3));
        // times, not mode numbers
        assert_eq!(nearest_solution(&[0.0, 0.5, 5.0], 1.0), Some(1));
        assert_eq!(nearest_solution(&[], 1.0), None);
        assert_eq!(nearest_solution(&at, f64::NAN), None);
    }

    #[test]
    fn mode_plot_ticks_are_positive_integers_only() {
        let marks = integer_mode_marks(egui_plot::GridInput {
            bounds: (0.8, 2.2),
            base_step_size: 0.1,
        });
        let vals: Vec<f64> = marks.iter().map(|m| m.value).collect();
        assert_eq!(vals, vec![1.0, 2.0]);
        assert_eq!(format_integer_mode_tick(marks[0], &(0.8..=2.2)), "1");
        assert_eq!(format_integer_mode_tick(marks[1], &(0.8..=2.2)), "2");
        assert_eq!(
            format_integer_mode_tick(
                egui_plot::GridMark {
                    value: 1.5,
                    step_size: 0.5
                },
                &(0.8..=2.2)
            ),
            ""
        );
        assert_eq!(
            format_integer_mode_tick(
                egui_plot::GridMark {
                    value: 0.0,
                    step_size: 1.0
                },
                &(0.0..=3.0)
            ),
            ""
        );

        let wide = integer_mode_marks(egui_plot::GridInput {
            bounds: (0.5, 25.0),
            base_step_size: 2.3,
        });
        assert!(!wide.is_empty());
        assert!(wide
            .iter()
            .all(|m| m.value >= 1.0 && (m.value - m.value.round()).abs() < 1e-9));
        assert!(wide
            .iter()
            .all(|m| !format_integer_mode_tick(*m, &(0.5..=25.0)).is_empty()));
    }

    #[test]
    fn parse_si_f64_handles_units_and_rejects_expressions() {
        assert_eq!(parse_si_f64("220 nm"), Some(2.2e-7));
        assert_eq!(parse_si_f64("500nm"), Some(5e-7));
        assert_eq!(parse_si_f64("1.55 µm"), Some(1.55e-6));
        assert_eq!(parse_si_f64("1.55 um"), Some(1.55e-6));
        assert_eq!(parse_si_f64("193.414 THz"), Some(193.414e12));
        assert_eq!(parse_si_f64("2.85"), Some(2.85));
        assert_eq!(parse_si_f64("2,85"), Some(2.85));
        assert_eq!(parse_si_f64("100 GPa"), Some(100e9));
        assert_eq!(parse_si_f64("-w/2"), None);
        assert_eq!(parse_si_f64("NaN"), None);
        assert_eq!(parse_si_f64("inf"), None);
    }

    #[test]
    fn geomui_parameter_boxes_have_readable_widths_and_num_id_accepts_si_text() {
        let ctx = egui::Context::default();
        let mut m = Model::new_2d();
        m.param("w", 5.0e-7);
        m.param("h_si", 2.2e-7);
        let r = m.rect("core", ("-w/2", 0.0), ("w/2", "h_si"));
        m.overlay(&[("Si", r)]);
        let mut list = m.list;
        let mut st = crate::geomui::State::default();

        let mut num_box_id = egui::Id::NULL;
        let mut num_rect = egui::Rect::NOTHING;
        let mut auto_num_rect = egui::Rect::NOTHING;
        let mut v = 0.05_f64;
        let mut v_auto = 1.0_f64;

        for _ in 0..2 {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                egui::CentralPanel::default().show(ui, |ui| {
                    ui.set_max_width(350.0);
                    crate::geomui::show(ui, &mut st, &mut list);
                    let resp = num_id(ui, "test_si_input", &mut v);
                    num_box_id = resp.id;
                    num_rect = resp.rect;
                    auto_num_rect = num(ui, &mut v_auto).rect;
                });
            });
            out.textures_delta.clear();
        }
        assert!(
            num_rect.width() >= 104.0,
            "num_id width={}",
            num_rect.width()
        );
        assert!(
            auto_num_rect.width() >= 104.0,
            "num width={}",
            auto_num_rect.width()
        );
        let focusable: Vec<egui::Rect> = ctx.viewport(|vp| {
            vp.prev_pass
                .widgets
                .get_layer(egui::LayerId::background())
                .filter(|w| w.enabled && w.sense.is_focusable())
                .map(|w| w.rect)
                .collect()
        });
        assert!(
            focusable.len() >= 2,
            "expected param_name and param_val focusable widgets"
        );
        let name_rect = focusable[0];
        let val_rect = focusable[1];
        assert!(
            name_rect.width() >= 72.0,
            "param_name width={}",
            name_rect.width()
        );
        assert!(
            val_rect.width() >= 104.0,
            "param_val width={}",
            val_rect.width()
        );

        // Focus num_id and simulate typing "220 nm"
        ctx.memory_mut(|mem| mem.request_focus(num_box_id));
        let mut raw = egui::RawInput::default();
        raw.events.push(egui::Event::Text("220 nm".into()));
        let mut changed = false;
        let mut out = ctx.run_ui(raw, |ui| {
            egui::CentralPanel::default().show(ui, |ui| {
                changed = num_id(ui, "test_si_input", &mut v).changed();
            });
        });
        out.textures_delta.clear();
        assert!(
            changed,
            "typing '220 nm' into focused num_id should mark changed"
        );
        assert!((v - 2.2e-7).abs() < 1e-18, "v={v}");
    }

    #[test]
    fn tabs_helpers_cover_materials_bcs_pml_and_scalars() {
        assert_eq!(friendly_material_name("silica"), "Fused silica");
        assert_eq!(
            classify_material_group(&json!({ "name": "gold", "kind": "metal" })),
            "Metals"
        );
        assert_eq!(
            classify_material_group(&json!({ "name": "nbn_sc", "superconducting": true })),
            "Superconductors"
        );
        assert_eq!(
            classify_material_group(&json!({ "name": "aln", "piezoelectric": true })),
            "Piezo"
        );
        assert_eq!(
            classify_material_group(&json!({ "name": "air", "kind": "fluid" })),
            "Thermal & Fluids"
        );
        assert_eq!(
            classify_material_group(&json!({ "name": "my_mat", "in_project": true })),
            "Custom"
        );

        assert_eq!(
            bc_compatibility_reason("dfs", "electrostatic", 2, "open"),
            Some("Requires 3D")
        );
        assert_eq!(
            bc_compatibility_reason("sms", "eigenfrequency", 3, "load"),
            Some("Static only")
        );
        assert_eq!(
            bc_compatibility_reason("sms", "static", 3, "pml"),
            Some("Requires dynamic study")
        );
        assert_eq!(bc_compatibility_reason("ems", "modes", 2, "pec"), None);

        let hidden_cart = pml_hidden_fields(
            &json!({ "coord": "cartesian", "profile": "kappa_polynomial", "auto_scale": false }),
            2,
        );
        assert!(hidden_cart.contains(&"r_in"));
        assert!(hidden_cart.contains(&"y"));
        assert!(hidden_cart.contains(&"curvature"));
        assert!(hidden_cart.contains(&"target_reflection"));

        let rho_prop = PropDesc::new(
            "rho",
            "Density",
            "kg/m^3",
            PropKind::Scalar,
            &["eigenfrequency"],
            None,
        );
        assert!(is_prop_needed_for_study("sms", "modes", &rho_prop));
        assert!(is_prop_needed_for_study("sms", "driven", &rho_prop));
        assert!(!is_prop_needed_for_study("sms", "static", &rho_prop));

        assert_eq!(format_clean_tick(6.200000000000001), "6.2");
        assert!(is_internal_json_scalar(
            "tls metadata",
            &nyx_engine::facade::physics::Scalar::Text("{}".into())
        ));
        assert!(is_internal_json_scalar(
            "field frame",
            &nyx_engine::facade::physics::Scalar::Text("{}".into())
        ));
        let units = DisplayUnits::from_settings("nm", "GHz");
        assert_eq!(
            format_result_scalar("f1 (Hz)", 6.2459e9, units),
            "6.246 GHz"
        );
        assert_eq!(
            format_result_scalar("radial share 1", 0.945, units),
            "94.5 %"
        );
    }

    #[test]
    fn driven_sparam_curves_computes_db_and_phase_and_filters_pairs() {
        use nyx_engine::facade::physics::cqed::DrivenPortData;
        let dp = DrivenPortData {
            freqs_hz: vec![5.0e9, 6.0e9],
            ports: vec!["1".into(), "2".into()],
            z0_ohm: vec![],
            s_matrix: vec![
                vec![vec![[0.1, 0.0], [0.0, 1.0]], vec![[0.0, 1.0], [0.1, 0.0]]],
                vec![vec![[1.0, 0.0], [0.5, 0.0]], vec![[0.5, 0.0], [1.0, 0.0]]],
            ],
            z_matrix: vec![],
            y_matrix: vec![],
            hdm_solves: 2,
            rom_dim: 4,
            anchor_freqs_hz: vec![5.0e9, 6.0e9],
            max_residual: 1e-6,
        };
        let (scale, unit, db) = driven_sparam_curves(&dp, None, false);
        assert_eq!((scale, unit), (1e9, "GHz"));
        assert_eq!(db.len(), 4);
        let s11 = &db.iter().find(|(n, _)| n == "S11").unwrap().1;
        assert!((s11[0][0] - 5.0).abs() < 1e-9);
        assert!((s11[0][1] - (-20.0)).abs() < 1e-6);
        assert!((s11[1][1] - 0.0).abs() < 1e-6);

        let (_, _, s21_phase) = driven_sparam_curves(&dp, Some((1, 0)), true);
        assert_eq!(s21_phase.len(), 1);
        assert_eq!(s21_phase[0].0, "S21");
        assert!((s21_phase[0].1[0][1] - 90.0).abs() < 1e-6);
        assert!((s21_phase[0].1[1][1] - 0.0).abs() < 1e-6);
    }

    #[test]
    fn field_component_strip_switches_components_and_complex_phase() {
        use nyx_engine::facade::physics::{Field, Solution, SolveResult};
        use nyx_engine::facade::{MixedDiscretisation, SimplexMesh};
        let mesh = MixedDiscretisation::from_simplex_mesh(&SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            vec![0, 1, 2],
            vec![1],
            vec![0, 1, 1, 2, 2, 0],
            vec![1, 1, 1],
        ))
        .unwrap();

        let mut rv = ResultView::new(
            "Modes".into(),
            Some("ems".into()),
            Arc::new(SolveResult {
                physics: "ems".into(),
                study: "modes".into(),
                order: 1,
                dim: 2,
                dofs: 3,
                seconds: 0.01,
                solutions: vec![Solution {
                    label: "m1".into(),
                    fields: vec![
                        Field::scalar("|E|", "V/m", vec![1.0, 2.0, 3.0]),
                        Field::scalar("Re Ex", "V/m", vec![1.0, 0.0, 0.0]),
                        Field::scalar("Im Ex", "V/m", vec![0.0, 1.0, 0.0]),
                    ],
                    ..Default::default()
                }],
                ..Default::default()
            }),
            &mesh,
        );
        rv.field = 1;
        rv.phase_rad = 1.0;

        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            egui::CentralPanel::default().show(ui, |ui| {
                field_component_strip(ui, &mut rv, false);
            });
        });
        out.textures_delta.clear();
        assert_eq!(rv.sols[0].fields[rv.field].name, "Re Ex");
    }

    #[test]
    fn resolve_material_key_and_migrate_preserve_assignments_across_renames_and_pml() {
        use nyx_engine::facade::geom::model::{Model, Op};

        let regions = vec![
            ("core".to_string(), "core".to_string()),
            ("clad".to_string(), "clad*".to_string()),
        ];
        assert_eq!(resolve_material_key(&regions, "clad"), "clad*");
        assert_eq!(resolve_material_key(&regions, "clad*"), "clad*");
        assert_eq!(resolve_material_key(&regions, "core*"), "core");
        assert_eq!(resolve_material_key(&regions, "missing*"), "missing");

        let mut app = App::with_context(egui::Context::default());
        crate::examples::blank(&mut app.engine, "ems", false).unwrap();
        app.adopt();

        let mut m = Model::new_2d();
        let r_clad = m.rect("r_clad", (-2e-6, -2e-6), (2e-6, 2e-6));
        let r_core = m.rect("r_core", (-5e-7, -5e-7), (5e-7, 5e-7));
        let r_win = m.rect("window", (-1.6e-6, -1.6e-6), (1.6e-6, 1.6e-6));
        m.overlay(&[("Clad", r_clad), ("Core", r_core)]);
        app.geom_edit = m.list.clone();
        assert!(app.push_edits());

        let mut spec = app.engine.project().spec("ems").unwrap().clone();
        spec.materials
            .insert("Clad".into(), MaterialAssign::Named("silica".into()));
        spec.materials
            .insert("Core".into(), MaterialAssign::Named("silicon".into()));
        app.set_problem("ems", &spec);

        // Atomic rename Core -> SiCore while preserving material assignment
        if let Some(f) = app
            .geom_edit
            .features
            .iter_mut()
            .find(|f| matches!(f.op, Op::Overlay { .. }))
        {
            if let Op::Overlay { regions, .. } = &mut f.op {
                regions[1].name = "SiCore".into();
            }
        }
        app.migrate_and_prune_materials(&[("Core".into(), "SiCore".into())]);
        let after_rename = &app.engine.project().spec("ems").unwrap().materials;
        assert_eq!(
            after_rename.get("SiCore"),
            Some(&MaterialAssign::Named("silicon".into()))
        );
        assert!(!after_rename.contains_key("Core"));

        // Adding Op::Pml over Clad transitions Clad -> Clad* without losing silica
        m.pml("pml_clad", r_win, &[], 4e-7, 4.0, 2.0);
        app.geom_edit = m.list;
        if let Some(f) = app
            .geom_edit
            .features
            .iter_mut()
            .find(|f| matches!(f.op, Op::Overlay { .. }))
        {
            if let Op::Overlay { regions, .. } = &mut f.op {
                regions[1].name = "SiCore".into();
            }
        }
        app.migrate_and_prune_materials(&[]);
        let with_pml = &app.engine.project().spec("ems").unwrap().materials;
        assert_eq!(
            with_pml.get("Clad*"),
            Some(&MaterialAssign::Named("silica".into()))
        );
        assert_eq!(
            with_pml.get("SiCore"),
            Some(&MaterialAssign::Named("silicon".into()))
        );

        // Removing Op::Pml transitions Clad* -> Clad without losing silica
        app.geom_edit.features.retain(|f| f.name != "pml_clad");
        app.migrate_and_prune_materials(&[]);
        let without_pml = &app.engine.project().spec("ems").unwrap().materials;
        assert_eq!(
            without_pml.get("Clad"),
            Some(&MaterialAssign::Named("silica".into()))
        );
        assert_eq!(
            without_pml.get("SiCore"),
            Some(&MaterialAssign::Named("silicon".into()))
        );
    }
}
