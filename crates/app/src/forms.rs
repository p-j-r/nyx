// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Forms drawn from descriptors: a study, a condition or the options of a physics are a list of `ParamDesc`s (name, label, unit, type and
//! range, default), and the form for them is made here, the same for every physics. A new physics needs no change in the window.

use crate::tabs::num_id;
use eframe::egui::{self, DragValue, Ui};
use nyx_engine::facade::physics::{ParamDesc, ParamKind};
use serde_json::{json, Map, Value};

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

/// Draws one row per parameter and writes what the person changes into `value` (creating an object from `Null` only when edited). A parameter that was not
/// touched stays absent, so the physics' default applies. True when something changed.
pub fn param_form(ui: &mut Ui, salt: &str, descs: &[ParamDesc], value: &mut Value) -> bool {
    if descs.is_empty() {
        return false;
    }
    let mut changed = false;
    egui::Grid::new(format!("form_{salt}")).num_columns(2).spacing([10.0, 4.0]).show(ui, |ui| {
        for d in descs {
            let given = value.as_object().and_then(|m| m.get(&d.name)).cloned();
            let mut set: Option<Value> = None;
            let resp_label = ui.label(label(d));
            if !d.doc.is_empty() {
                resp_label.on_hover_text(&d.doc);
            }
            match &d.kind {
                ParamKind::Number { default, min, max } => {
                    let prev = given.as_ref().and_then(Value::as_f64).unwrap_or(*default);
                    let mut v = prev;
                    if num_id(ui, (&d.name, 0usize), &mut v).changed() && v != prev {
                        if let Some(lo) = min {
                            v = v.max(*lo);
                        }
                        if let Some(hi) = max {
                            v = v.min(*hi);
                        }
                        set = Some(json!(v));
                    }
                }
                ParamKind::Integer { default, min, max } => {
                    let mut v = given.as_ref().and_then(Value::as_i64).unwrap_or(*default);
                    let r = ui.push_id((&d.name, "int"), |ui| ui.add(DragValue::new(&mut v).range(min.unwrap_or(i64::MIN / 2)..=max.unwrap_or(i64::MAX / 2)))).inner;
                    if r.changed() {
                        set = Some(json!(v));
                    }
                }
                ParamKind::Bool { default } => {
                    let mut v = given.as_ref().and_then(Value::as_bool).unwrap_or(*default);
                    if ui.push_id((&d.name, "bool"), |ui| ui.checkbox(&mut v, "")).inner.changed() {
                        set = Some(json!(v));
                    }
                }
                ParamKind::Choice { options, default } => {
                    let cur = given.as_ref().and_then(Value::as_str).unwrap_or(default).to_string();
                    let mut pick = cur.clone();
                    egui::ComboBox::from_id_salt(format!("choice_{salt}_{}", d.name)).selected_text(&cur).show_ui(ui, |ui| {
                        for o in options {
                            ui.selectable_value(&mut pick, o.clone(), o);
                        }
                    });
                    if pick != cur {
                        set = Some(json!(pick));
                    }
                }
                ParamKind::Vector { len, default } => {
                    let prev: Vec<f64> = given.as_ref().and_then(Value::as_array).map(|a| a.iter().filter_map(Value::as_f64).collect()).filter(|v: &Vec<f64>| v.len() == *len).unwrap_or_else(|| default.clone());
                    let mut v = prev.clone();
                    let mut edited = false;
                    ui.horizontal(|ui| {
                        for (k, x) in v.iter_mut().enumerate() {
                            edited |= num_id(ui, (&d.name, k), x).changed();
                        }
                    });
                    if edited && v != prev {
                        set = Some(json!(v));
                    }
                }
                ParamKind::Text { default } => {
                    let mut s = given.as_ref().and_then(Value::as_str).unwrap_or(default).to_string();
                    if ui.add(egui::TextEdit::singleline(&mut s).id(ui.make_persistent_id((&d.name, "text"))).min_size(egui::vec2(110.0, 28.0)).desired_width(180.0)).changed() {
                        set = Some(json!(s));
                    }
                }
                ParamKind::Names { default } => {
                    let cur: Vec<String> = given.as_ref().and_then(Value::as_array).map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_string)).collect()).unwrap_or_else(|| default.clone());
                    let mut s = cur.join(", ");
                    if ui.add(egui::TextEdit::singleline(&mut s).id(ui.make_persistent_id((&d.name, "names"))).min_size(egui::vec2(110.0, 28.0)).desired_width(180.0).hint_text("region names, comma separated")).changed() {
                        let names: Vec<String> = s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect();
                        set = Some(json!(names));
                    }
                }
                ParamKind::Numbers { default } => {
                    let cur: Vec<f64> = given.as_ref().and_then(Value::as_array).map(|a| a.iter().filter_map(Value::as_f64).collect()).unwrap_or_else(|| default.clone());
                    let mut s = cur.iter().map(f64::to_string).collect::<Vec<_>>().join(", ");
                    if ui.add(egui::TextEdit::singleline(&mut s).id(ui.make_persistent_id((&d.name, "numbers"))).min_size(egui::vec2(110.0, 28.0)).desired_width(180.0).hint_text("numbers, comma separated")).changed() {
                        if let Ok(nums) = s.split(',').map(str::trim).filter(|x| !x.is_empty()).map(|x| x.parse::<f64>()).collect::<Result<Vec<f64>, _>>() {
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
                value.as_object_mut().expect("an object").insert(d.name.clone(), v);
                changed = true;
            }
            ui.end_row();
        }
    });
    changed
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
            kind: ParamKind::Number { default, min: None, max: None },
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
