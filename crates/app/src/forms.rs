// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Forms drawn from descriptors: a study, a condition or the options of a physics are a list of `ParamDesc`s (name, label, unit, type and
//! range, default), and the form for them is made here, the same for every physics. A new physics needs no change in the window.

use crate::fmt::{self, DisplayUnits};
use crate::tabs::num_id;
use crate::theme;
use eframe::egui::{self, DragValue, RichText, Ui};
use nyx_engine::facade::physics::{ParamDesc, ParamKind};
use serde_json::{json, Map, Value};

/// Options for [`param_form_grouped`]: display units, conditional visibility, Basic/Advanced grouping,
/// region multi-select choices, inline hints, and soft sanity warnings.
pub struct FormOptions<'a> {
    pub units: DisplayUnits,
    pub available_regions: &'a [String],
    pub advanced: &'a [&'a str],
    pub advanced_title: &'a str,
    pub advanced_summary: Option<String>,
    pub hidden: &'a [&'a str],
    pub hints: &'a [(&'a str, &'a str)],
    #[allow(clippy::type_complexity)]
    pub sanity_warn: Option<&'a dyn Fn(&str, f64) -> Option<String>>,
}

impl Default for FormOptions<'_> {
    fn default() -> Self {
        Self {
            units: DisplayUnits::default(),
            available_regions: &[],
            advanced: &[],
            advanced_title: "Advanced",
            advanced_summary: None,
            hidden: &[],
            hints: &[],
            sanity_warn: None,
        }
    }
}

/// The JSON value a descriptor gives a parameter that was not set.
pub fn default_value(d: &ParamDesc) -> Value {
    match &d.kind {
        ParamKind::Number { default, .. } => json!(default),
        ParamKind::Integer { default, .. } => json!(default),
        ParamKind::Bool { default } => json!(default),
        ParamKind::Choice { default, .. } => json!(default),
        ParamKind::Vector { default, .. } => json!(default),
        ParamKind::Text { default } => json!(default),
        ParamKind::Names { default } => json!(default),
        ParamKind::Numbers { default } => json!(default),
    }
}

/// Makes `value` an object holding every required parameter (with its default): a study or condition that is created must be complete.
pub fn fill_required(descs: &[ParamDesc], value: &mut Value) {
    if !value.is_object() {
        *value = Value::Object(Map::new());
    }
    let m = value.as_object_mut().expect("an object");
    for d in descs {
        if d.required && !m.contains_key(&d.name) {
            m.insert(d.name.clone(), default_value(d));
        }
    }
}

/// Populates required defaults for a study and, for a `driven` study without non-empty `freqs_hz`, inserts `f_min` and `f_max` defaults if absent.
pub fn fill_study_defaults(study_kind: &str, descs: &[ParamDesc], value: &mut Value) {
    fill_required(descs, value);
    if study_kind == "driven" {
        let m = value.as_object_mut().expect("an object");
        let has_freqs = m
            .get("freqs_hz")
            .and_then(Value::as_array)
            .is_some_and(|a| !a.is_empty());
        if !has_freqs {
            for name in ["f_min", "f_max"] {
                if !m.contains_key(name) {
                    if let Some(d) = descs.iter().find(|d| d.name == name) {
                        m.insert(d.name.clone(), default_value(d));
                    }
                }
            }
        }
    }
}

fn label(d: &ParamDesc) -> String {
    if d.unit.is_empty() {
        d.label.clone()
    } else {
        format!("{} [{}]", d.label, d.unit)
    }
}

fn si_readout(unit: &str, v: f64, units: DisplayUnits) -> Option<String> {
    if !v.is_finite() || v == 0.0 {
        return None;
    }
    match unit {
        "m" => Some(fmt::length_with(v, units.length)),
        "Hz" if v > 0.0 => Some(fmt::freq_with(v, units.frequency)),
        "s" | "Pa" | "F" | "H" | "V" | "A" | "W" | "Ohm" if v.abs() < 1e-2 || v.abs() >= 1e3 => {
            Some(fmt::si(v, unit))
        }
        _ => None,
    }
}

fn fmt_num_compact(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v}");
    }
    if v == 0.0 {
        return "0".into();
    }
    if v.abs() >= 1e5 || v.abs() < 1e-3 {
        format!("{v:.2e}")
    } else {
        let s = format!("{v:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn auto_advanced_summary(adv: &[&ParamDesc], value: &Value, units: DisplayUnits) -> String {
    let mut parts = Vec::new();
    for d in adv.iter().take(3) {
        let given = value.as_object().and_then(|m| m.get(&d.name));
        let text = match &d.kind {
            ParamKind::Number { default, .. } => {
                let v = given.and_then(Value::as_f64).unwrap_or(*default);
                si_readout(&d.unit, v, units).unwrap_or_else(|| fmt_num_compact(v))
            }
            ParamKind::Integer { default, .. } => {
                let v = given.and_then(Value::as_i64).unwrap_or(*default);
                format!("{v}")
            }
            ParamKind::Bool { default } => {
                let v = given.and_then(Value::as_bool).unwrap_or(*default);
                if v { "on" } else { "off" }.to_string()
            }
            ParamKind::Choice { default, .. } => {
                given.and_then(Value::as_str).unwrap_or(default).to_string()
            }
            ParamKind::Names { default } => {
                let n = given
                    .and_then(Value::as_array)
                    .map(|a| a.len())
                    .unwrap_or(default.len());
                format!("{n} selected")
            }
            ParamKind::Numbers { default } => {
                let n = given
                    .and_then(Value::as_array)
                    .map(|a| a.len())
                    .unwrap_or(default.len());
                format!("{n} values")
            }
            ParamKind::Text { default } => {
                let s = given.and_then(Value::as_str).unwrap_or(default);
                if s.is_empty() {
                    "empty".into()
                } else {
                    fmt::ellipsize(s, 14)
                }
            }
            ParamKind::Vector { .. } => "vector".into(),
        };
        parts.push(format!("{}: {text}", d.label));
    }
    if adv.len() > 3 {
        parts.push(format!("+{} more", adv.len() - 3));
    }
    parts.join(" · ")
}

fn draw_param_grid(
    ui: &mut Ui,
    grid_id: String,
    salt: &str,
    descs: &[&ParamDesc],
    value: &mut Value,
    opts: &FormOptions<'_>,
) -> bool {
    if descs.is_empty() {
        return false;
    }
    let mut changed = false;
    egui::Grid::new(grid_id)
        .num_columns(2)
        .spacing([10.0, 4.0])
        .show(ui, |ui| {
            for d in descs {
                let given = value.as_object().and_then(|m| m.get(&d.name)).cloned();
                let mut set: Option<Value> = None;
                let resp_label = ui.label(label(d));
                if !d.doc.is_empty() {
                    resp_label.on_hover_text(&d.doc);
                }
                let hint = opts
                    .hints
                    .iter()
                    .find(|(k, _)| *k == d.name)
                    .map(|(_, h)| *h);
                match &d.kind {
                    ParamKind::Number { default, min, max } => {
                        let prev = given.as_ref().and_then(Value::as_f64).unwrap_or(*default);
                        let mut v = prev;
                        let warn = opts.sanity_warn.as_ref().and_then(|f| f(&d.name, v));
                        let readout = si_readout(&d.unit, v, opts.units);
                        let mut draw_input = |ui: &mut Ui| {
                            ui.horizontal(|ui| {
                                if num_id(ui, (&d.name, 0usize), &mut v).changed() && v != prev {
                                    if let Some(lo) = min {
                                        v = v.max(*lo);
                                    }
                                    if let Some(hi) = max {
                                        v = v.min(*hi);
                                    }
                                    set = Some(json!(v));
                                }
                                if let Some(ro) = &readout {
                                    ui.weak(ro);
                                }
                            });
                        };
                        if warn.is_some() || hint.is_some() {
                            ui.vertical(|ui| {
                                draw_input(ui);
                                if let Some(h) = hint {
                                    ui.weak(h);
                                }
                                if let Some(w) = warn {
                                    ui.label(
                                        RichText::new(w)
                                            .small()
                                            .color(theme::activity_text(ui.ctx())),
                                    );
                                }
                            });
                        } else {
                            draw_input(ui);
                        }
                    }
                    ParamKind::Integer { default, min, max } => {
                        let mut v = given.as_ref().and_then(Value::as_i64).unwrap_or(*default);
                        let warn = opts.sanity_warn.as_ref().and_then(|f| f(&d.name, v as f64));
                        let mut draw_int = |ui: &mut Ui| {
                            let r = ui
                                .push_id((&d.name, "int"), |ui| {
                                    ui.add(DragValue::new(&mut v).range(
                                        min.unwrap_or(i64::MIN / 2)..=max.unwrap_or(i64::MAX / 2),
                                    ))
                                })
                                .inner;
                            if r.changed() {
                                set = Some(json!(v));
                            }
                        };
                        if warn.is_some() || hint.is_some() {
                            ui.vertical(|ui| {
                                draw_int(ui);
                                if let Some(h) = hint {
                                    ui.weak(h);
                                }
                                if let Some(w) = warn {
                                    ui.label(
                                        RichText::new(w)
                                            .small()
                                            .color(theme::activity_text(ui.ctx())),
                                    );
                                }
                            });
                        } else {
                            draw_int(ui);
                        }
                    }
                    ParamKind::Bool { default } => {
                        let mut v = given.as_ref().and_then(Value::as_bool).unwrap_or(*default);
                        ui.horizontal_wrapped(|ui| {
                            if ui
                                .push_id((&d.name, "bool"), |ui| ui.checkbox(&mut v, ""))
                                .inner
                                .changed()
                            {
                                set = Some(json!(v));
                            }
                            if let Some(h) = hint {
                                ui.weak(h);
                            }
                        });
                    }
                    ParamKind::Choice { options, default } => {
                        let cur = given
                            .as_ref()
                            .and_then(Value::as_str)
                            .unwrap_or(default)
                            .to_string();
                        let mut pick = cur.clone();
                        ui.horizontal_wrapped(|ui| {
                            egui::ComboBox::from_id_salt(format!("choice_{salt}_{}", d.name))
                                .selected_text(&cur)
                                .show_ui(ui, |ui| {
                                    for o in options {
                                        ui.selectable_value(&mut pick, o.clone(), o);
                                    }
                                });
                            if let Some(h) = hint {
                                ui.weak(h);
                            }
                        });
                        if pick != cur {
                            set = Some(json!(pick));
                        }
                    }
                    ParamKind::Vector { len, default } => {
                        let prev: Vec<f64> = given
                            .as_ref()
                            .and_then(Value::as_array)
                            .map(|a| a.iter().filter_map(Value::as_f64).collect())
                            .filter(|v: &Vec<f64>| v.len() == *len)
                            .unwrap_or_else(|| default.clone());
                        let mut v = prev.clone();
                        let mut edited = false;
                        ui.horizontal(|ui| {
                            for (k, x) in v.iter_mut().enumerate() {
                                edited |= num_id(ui, (&d.name, k), x).changed();
                            }
                            if d.unit == "m" && v.iter().any(|&x| x != 0.0 && x.is_finite()) {
                                let ro: Vec<String> = v
                                    .iter()
                                    .map(|&x| fmt::length_with(x, opts.units.length))
                                    .collect();
                                ui.weak(format!("({})", ro.join(", ")));
                            }
                        });
                        if edited && v != prev {
                            set = Some(json!(v));
                        }
                    }
                    ParamKind::Text { default } => {
                        let mut s = given
                            .as_ref()
                            .and_then(Value::as_str)
                            .unwrap_or(default)
                            .to_string();
                        ui.horizontal_wrapped(|ui| {
                            if ui
                                .add(
                                    egui::TextEdit::singleline(&mut s)
                                        .id(ui.make_persistent_id((&d.name, "text")))
                                        .min_size(egui::vec2(110.0, 28.0))
                                        .desired_width(180.0),
                                )
                                .changed()
                            {
                                set = Some(json!(s));
                            }
                            if let Some(h) = hint {
                                ui.weak(h);
                            }
                        });
                    }
                    ParamKind::Names { default } => {
                        let cur: Vec<String> = given
                            .as_ref()
                            .and_then(Value::as_array)
                            .map(|a| {
                                a.iter()
                                    .filter_map(|x| x.as_str().map(str::to_string))
                                    .collect()
                            })
                            .unwrap_or_else(|| default.clone());
                        if !opts.available_regions.is_empty() {
                            let mut all_opts = opts.available_regions.to_vec();
                            for c in &cur {
                                if !all_opts.contains(c) {
                                    all_opts.push(c.clone());
                                }
                            }
                            ui.horizontal_wrapped(|ui| {
                                for rname in &all_opts {
                                    let was = cur.contains(rname);
                                    let mut on = was;
                                    if ui
                                        .push_id((&d.name, "reg", rname), |ui| {
                                            ui.checkbox(&mut on, rname)
                                        })
                                        .inner
                                        .changed()
                                        && on != was
                                    {
                                        let mut next = cur.clone();
                                        if on {
                                            if !next.contains(rname) {
                                                next.push(rname.clone());
                                            }
                                        } else {
                                            next.retain(|x| x != rname);
                                        }
                                        set = Some(json!(next));
                                    }
                                }
                            });
                        } else {
                            let mut s = cur.join(", ");
                            if ui
                                .add(
                                    egui::TextEdit::singleline(&mut s)
                                        .id(ui.make_persistent_id((&d.name, "names")))
                                        .min_size(egui::vec2(110.0, 28.0))
                                        .desired_width(180.0)
                                        .hint_text("region names, comma separated"),
                                )
                                .changed()
                            {
                                let names: Vec<String> = s
                                    .split(',')
                                    .map(|x| x.trim().to_string())
                                    .filter(|x| !x.is_empty())
                                    .collect();
                                set = Some(json!(names));
                            }
                        }
                    }
                    ParamKind::Numbers { default } => {
                        let cur: Vec<f64> = given
                            .as_ref()
                            .and_then(Value::as_array)
                            .map(|a| a.iter().filter_map(Value::as_f64).collect())
                            .unwrap_or_else(|| default.clone());
                        let mut s = cur
                            .iter()
                            .map(f64::to_string)
                            .collect::<Vec<_>>()
                            .join(", ");
                        if ui
                            .add(
                                egui::TextEdit::singleline(&mut s)
                                    .id(ui.make_persistent_id((&d.name, "numbers")))
                                    .min_size(egui::vec2(110.0, 28.0))
                                    .desired_width(180.0)
                                    .hint_text("numbers, comma separated"),
                            )
                            .changed()
                        {
                            if let Ok(nums) = s
                                .split(',')
                                .map(str::trim)
                                .filter(|x| !x.is_empty())
                                .map(|x| x.parse::<f64>())
                                .collect::<Result<Vec<f64>, _>>()
                            {
                                if nums.iter().all(|x| x.is_finite()) {
                                    set = Some(json!(nums));
                                }
                            }
                        }
                    }
                }
                if let Some(v) = set {
                    if !value.is_object() {
                        *value = Value::Object(Map::new());
                    }
                    value
                        .as_object_mut()
                        .expect("an object")
                        .insert(d.name.clone(), v);
                    changed = true;
                }
                ui.end_row();
            }
        });
    changed
}

/// Draws a descriptor form with optional Basic/Advanced grouping, hidden fields, SI readouts,
/// multi-select region checkboxes, inline hints, and soft sanity warnings.
pub fn param_form_grouped(
    ui: &mut Ui,
    salt: &str,
    descs: &[ParamDesc],
    value: &mut Value,
    opts: &FormOptions<'_>,
) -> bool {
    if descs.is_empty() {
        return false;
    }
    let visible: Vec<&ParamDesc> = descs
        .iter()
        .filter(|d| !opts.hidden.contains(&d.name.as_str()))
        .collect();
    if visible.is_empty() {
        return false;
    }
    let (basic, adv): (Vec<&ParamDesc>, Vec<&ParamDesc>) = if opts.advanced.is_empty() {
        (visible, Vec::new())
    } else {
        visible
            .into_iter()
            .partition(|d| !opts.advanced.contains(&d.name.as_str()))
    };
    let basic_id = if adv.is_empty() {
        format!("form_{salt}")
    } else {
        format!("form_{salt}_basic")
    };
    let mut changed = draw_param_grid(ui, basic_id, salt, &basic, value, opts);
    if !adv.is_empty() {
        ui.add_space(4.0);
        let hdr_id = ui.make_persistent_id(("adv_group", salt));
        let cs = egui::collapsing_header::CollapsingState::load_with_default_open(
            ui.ctx(),
            hdr_id,
            false,
        );
        let is_open = cs.is_open();
        let title = if opts.advanced_title.is_empty() {
            "Advanced"
        } else {
            opts.advanced_title
        };
        let summary = (!is_open).then(|| {
            opts.advanced_summary
                .clone()
                .unwrap_or_else(|| auto_advanced_summary(&adv, value, opts.units))
        });
        cs.show_header(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new(title).strong());
                if let Some(s) = &summary {
                    if !s.is_empty() {
                        ui.weak(s);
                    }
                }
            });
        })
        .body(|ui| {
            changed |= draw_param_grid(ui, format!("form_{salt}_adv"), salt, &adv, value, opts);
        });
    }
    changed
}

/// Draws one row per parameter and writes what the person changes into `value` (creating an object from `Null` only when edited). A parameter that was not
/// touched stays absent, so the physics' default applies. True when something changed.
#[allow(dead_code)]
pub fn param_form(ui: &mut Ui, salt: &str, descs: &[ParamDesc], value: &mut Value) -> bool {
    param_form_grouped(ui, salt, descs, value, &FormOptions::default())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn num_desc(name: &str, required: bool, default: f64) -> ParamDesc {
        ParamDesc {
            name: name.into(),
            label: name.into(),
            unit: "Hz".into(),
            doc: String::new(),
            required,
            kind: ParamKind::Number {
                default,
                min: None,
                max: None,
            },
        }
    }

    fn numbers_desc(name: &str) -> ParamDesc {
        ParamDesc {
            name: name.into(),
            label: name.into(),
            unit: "Hz".into(),
            doc: String::new(),
            required: false,
            kind: ParamKind::Numbers { default: vec![] },
        }
    }

    #[test]
    fn param_form_does_not_mutate_null_on_readonly_draw() {
        let descs = vec![num_desc("tol", false, 1e-6)];
        let mut value = Value::Null;
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let changed = param_form(ui, "readonly_test", &descs, &mut value);
            assert!(!changed);
        });
        out.textures_delta.clear();
        assert_eq!(value, Value::Null);
    }

    #[test]
    fn param_form_grouped_supports_advanced_hidden_regions_units_and_sanity() {
        let descs = vec![
            num_desc("freq", true, 5e8),
            ParamDesc::number("thickness", "Thickness", "m", 5e-7, ""),
            ParamDesc::integer("passes", "Passes", 1, 1, ""),
            ParamDesc::names("inactive", "Inactive", ""),
        ];
        let mut value = Value::Null;
        let regions = vec!["core".to_string(), "air".to_string()];
        let warn_fn = |name: &str, v: f64| -> Option<String> {
            (name == "freq" && v < 1e9).then(|| "below 1 GHz".to_string())
        };
        let opts = FormOptions {
            units: DisplayUnits::from_settings("nm", "MHz"),
            available_regions: &regions,
            advanced: &["passes"],
            advanced_title: "Advanced: adaptivity",
            advanced_summary: Some("1 pass, tol 1e-3".into()),
            hidden: &["thickness"],
            hints: &[("freq", "optical range")],
            sanity_warn: Some(&warn_fn),
        };
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let changed = param_form_grouped(ui, "grouped_test", &descs, &mut value, &opts);
            assert!(!changed);
        });
        out.textures_delta.clear();
        assert_eq!(value, Value::Null);
        assert_eq!(si_readout("m", 5e-7, opts.units).as_deref(), Some("500 nm"));
        assert_eq!(
            si_readout("Hz", 5e8, opts.units).as_deref(),
            Some("500 MHz")
        );
    }

    #[test]
    fn fill_study_defaults_populates_driven_bounds_unless_freqs_hz_given() {
        let descs = vec![
            num_desc("f_min", false, 1e9),
            num_desc("f_max", false, 2e9),
            numbers_desc("freqs_hz"),
            num_desc("n_points", true, 11.0),
            num_desc("optional_bc", false, 0.0),
        ];

        let mut v = Value::Null;
        fill_study_defaults("driven", &descs, &mut v);
        assert_eq!(v.get("f_min"), Some(&json!(1e9)));
        assert_eq!(v.get("f_max"), Some(&json!(2e9)));
        assert_eq!(v.get("n_points"), Some(&json!(11.0)));
        assert!(v.get("optional_bc").is_none());

        let mut v_empty_freqs = json!({ "freqs_hz": [] });
        fill_study_defaults("driven", &descs, &mut v_empty_freqs);
        assert_eq!(v_empty_freqs.get("f_min"), Some(&json!(1e9)));
        assert_eq!(v_empty_freqs.get("f_max"), Some(&json!(2e9)));

        let mut v_with_freqs = json!({ "freqs_hz": [1.5e9] });
        fill_study_defaults("driven", &descs, &mut v_with_freqs);
        assert!(v_with_freqs.get("f_min").is_none());
        assert!(v_with_freqs.get("f_max").is_none());
        assert_eq!(v_with_freqs.get("n_points"), Some(&json!(11.0)));

        let mut v_other = Value::Null;
        fill_study_defaults("modes", &descs, &mut v_other);
        assert!(v_other.get("f_min").is_none());
        assert!(v_other.get("f_max").is_none());
        assert_eq!(v_other.get("n_points"), Some(&json!(11.0)));
    }
}
